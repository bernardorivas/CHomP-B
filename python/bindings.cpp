// CHomP-B. MIT license. See LICENSE.
#include <chomp_b/Components.h>
#include <chomp_b/Connection.h>
#include <chomp_b/CubicalMatching.h>
#include <chomp_b/Grading.h>
#include <chomp_b/Homology.h>
#include <chomp_b/Order.h>
#include <chomp_b/RookComplex.h>
#include <chomp_b/RookMatching.h>

#include <pybind11/numpy.h>
#include <pybind11/pybind11.h>
#include <pybind11/stl.h>

#include <cstdint>
#include <stdexcept>
#include <vector>

namespace py = pybind11;
#ifdef CHOMP_B_INTEGRAL
void bind_integral(py::module_&, py::class_<chomp_b::RookComplex>&,
                   py::class_<chomp_b::CubicalPair>&, py::class_<chomp_b::RookMatching>&,
                   py::class_<chomp_b::CubicalMatching>&);
#endif
namespace {
using namespace chomp_b;
using Graph = std::vector<std::vector<std::size_t>>;
using Array = py::array_t<std::int64_t, py::array::c_style>;
using Points = std::vector<std::vector<std::int64_t>>;
using Keys = std::vector<std::pair<std::vector<std::int64_t>, std::uint64_t>>;

template<class Model>
void bind_matching(py::class_<Model>& model) {
    model
        .def_property_readonly("grades", [](const Model& m) { return m.grades(); },
                               "Grades of critical cells by degree before algebraic reduction.")
        .def_property_readonly("pair_grades", [](const Model& m) { return m.pair_grades(); },
                               "One grade per canceled pair, indexed by source degree.")
        .def("connection_matrix", [](const Model& m, std::int64_t prime) {
            return m.connection_matrix(prime);
        }, py::arg("prime"), py::call_guard<py::gil_scoped_release>());
}

struct PaddedGrid {
    std::vector<std::size_t> boxes;
    std::size_t count, top;
};

PaddedGrid read_grid(const py::object& source, std::size_t max_cells) {
    // Transfer only integer data. PyCHomP and this extension need not
    // have been built with matching pybind11 internals.
    const auto cells = source.attr("complex")();
    const auto boxes = cells.attr("boxes")().cast<std::vector<std::size_t>>();
    const auto count = cells.attr("size")().cast<std::size_t>();
    const auto top = cells.attr("size")(boxes.size()).cast<std::size_t>();
    if (count > max_cells || top > count)
        throw std::invalid_argument("Invalid or oversized padded grid.");
    return {boxes, count, top};
}

RookMatching rook_matching(const std::vector<std::size_t>& boxes,
                           const std::vector<std::int64_t>& top, std::size_t limit) {
    return RookMatching(boxes, top, limit);
}

template<class Build>
auto from_dsgrn(const py::object& graded, std::size_t max_cells, Build build) {
    const auto grid = read_grid(graded, max_cells);
    const auto value = graded.attr("value");
    std::vector<std::int64_t> grades;
    grades.reserve(grid.top);
    for (auto cell = grid.count - grid.top; cell < grid.count; ++cell)
        grades.push_back(value(cell).cast<std::int64_t>());
    py::gil_scoped_release release;
    return build(grid.boxes, grades, max_cells);
}

template<class Build>
auto from_graph(const py::object& graph, std::size_t max_cells, Build build) {
    const auto grid = read_grid(graph, max_cells);
    const auto first = grid.count - grid.top;
    auto local = [&](py::handle id) {
        const auto v = py::cast<std::size_t>(id);
        if (v < first || v >= grid.count)
            throw std::out_of_range("Expected a padded top-cell ID.");
        return v - first;
    };
    const auto adjacency = graph.attr("adjacency_lists")().cast<py::dict>();
    Graph rows(grid.top);
    // Iteration order fixes the grade numbers of incomparable components.
    for (auto item : adjacency) {
        auto& targets = rows[local(item.first)];
        for (auto target : py::reinterpret_borrow<py::iterable>(item.second))
            targets.push_back(local(target));
    }
    py::gil_scoped_release release;
    std::vector<std::int64_t> grades(grid.top);
    std::int64_t grade = 0;
    for_each_component(grid.top, [&](std::size_t v) -> const Graph::value_type& { return rows[v]; },
        [&](auto start, auto end, bool) {
            for (; start != end; ++start) grades[*start] = grade;
            ++grade;
        });
    return build(grid.boxes, grades, max_cells);
}

std::vector<CubicalCell> as_cells(Keys keys) {
    std::vector<CubicalCell> cells;
    cells.reserve(keys.size());
    for (auto& item : keys)
        cells.push_back({std::move(item.first), item.second});
    return cells;
}

Homology compute_homology(const std::vector<std::size_t>& counts, const ChainEntries& boundary,
                          std::int64_t prime, const py::object& chain_map) {
    if (chain_map.is_none()) {
        py::gil_scoped_release release;
        return homology(counts, boundary, prime);
    }
    const auto maps = chain_map.cast<ChainEntries>();
    py::gil_scoped_release release;
    return homology(counts, boundary, prime, maps);
}

std::vector<Points> dense_maps(const Homology& result) {
    std::vector<Points> matrices;
    for (const auto& columns : result.induced_columns) {
        matrices.emplace_back(columns.size(), std::vector<std::int64_t>(columns.size()));
        for (std::size_t j = 0; j < columns.size(); ++j)
            for (const auto& item : columns[j])
                matrices.back()[item.first][j] = item.second;
    }
    return matrices;
}

RootOrder root_order(bool ascending) {
    return ascending ? RootOrder::ascending : RootOrder::descending;
}

struct Row {
    const std::int64_t* data;
    std::size_t length;
    const std::int64_t* begin() const { return data; }
    std::size_t size() const { return length; }
};

FlowComponents csr_components(const Array& offsets, const Array& targets, bool ascending) {
    // Keep the GIL while borrowing the buffers. Callers must keep external
    // writers away from these arrays throughout the traversal.
    for (const auto* array : {&offsets, &targets}) {
        if (array->ndim() != 1 ||
            reinterpret_cast<std::uintptr_t>(array->data()) % alignof(std::int64_t) != 0)
            throw std::invalid_argument("Expected aligned one-dimensional CSR arrays.");
    }
    const auto* starts = offsets.data();
    if (offsets.size() == 0 || starts[0] != 0 || starts[offsets.size() - 1] != targets.size())
        throw std::invalid_argument("Offsets must span all targets starting at zero.");
    const auto count = static_cast<std::size_t>(offsets.size() - 1);
    for (std::size_t v = 0; v < count; ++v)
        if (starts[v + 1] < starts[v])
            throw std::invalid_argument("Offsets must be nondecreasing.");
    const auto* data = targets.data();
    return condense(count, [&](std::size_t v) {
        return Row{starts[v] ? data + starts[v] : data,
                   static_cast<std::size_t>(starts[v + 1] - starts[v])};
    }, root_order(ascending));
}
} // namespace

PYBIND11_MODULE(chomp_b, m) {
    using namespace chomp_b;
    m.doc() = "Flow components, signed cubical chains and homology.";
    py::class_<ConnectionMatrix>(m, "ConnectionMatrix")
        .def_readonly("prime", &ConnectionMatrix::prime)
        .def_readonly("counts", &ConnectionMatrix::counts)
        .def_readonly("grades", &ConnectionMatrix::grades)
        .def_readonly("boundary", &ConnectionMatrix::boundary)
        .def_readonly("betti_by_grade", &ConnectionMatrix::betti_by_grade);
    m.def("connection_matrix", &connection_matrix, py::arg("grades"), py::arg("boundary"),
          py::arg("prime"), py::call_guard<py::gil_scoped_release>(),
          "Cancel equal-grade pairs in a filtered complex. Cell grades are grouped by degree.");
    py::class_<RookComplex> rook(m, "RookComplex");
    rook
        .def_readonly("grades", &RookComplex::grades)
        .def_readonly("boundary", &RookComplex::boundary)
        .def("connection_matrix", [](const RookComplex& cells, std::int64_t prime) {
            return connection_matrix(cells.grades, cells.boundary, prime);
        }, py::arg("prime"), py::call_guard<py::gil_scoped_release>());
    py::class_<RookMatching> matching(m, "RookMatching");
    py::class_<CubicalMatching> cubical(m, "CubicalMatching");
    bind_matching(matching);
    bind_matching(cubical);
    auto builders = [&](const char* direct, const char* graded, const char* graph, auto build) {
        m.def(direct, build, py::arg("boxes"), py::arg("top_grades"),
              py::arg("max_cells") = 1000000, py::call_guard<py::gil_scoped_release>(),
              "Extend padded top grades using flattened wrap, then remove right-fringe cells.");
        m.def(graded, [build](const py::object& source, std::size_t limit) {
            return from_dsgrn(source, limit, build);
        }, py::arg("graded"), py::arg("max_cells") = 1000000,
           "Read the top grades from DSGRN.Blowup.ConleyMorseGraph's third result.");
        m.def(graph, [build](const py::object& source, std::size_t limit) {
            return from_graph(source, limit, build);
        }, py::arg("graph"), py::arg("max_cells") = 1000000,
           "Compute the filtration directly from a DSGRN cubical blowup graph.");
    };
    builders("rook_complex", "rook_from_dsgrn", "rook_from_graph", &rook_complex);
    builders("rook_matching", "rook_matching_from_dsgrn", "rook_matching_from_graph", &rook_matching);
    py::class_<Homology>(m, "Homology")
        .def_readonly("prime", &Homology::prime)
        .def_readonly("betti", &Homology::betti)
        .def_readonly("boundary_ranks", &Homology::boundary_ranks)
        .def_readonly("cycles", &Homology::cycles)
        .def_readonly("induced_columns", &Homology::induced_columns)
        .def_property_readonly("induced_maps", &dense_maps,
            "Materialize the induced endomorphism in each degree as a dense row-major matrix.");
    m.def("homology", &compute_homology, py::arg("counts"), py::arg("boundary"),
          py::arg("prime"), py::arg("chain_map") = py::none(),
          "Compute cycles and an optional induced map from signed (row, column, value) triples by degree.");
    m.def("betti_numbers", &betti_numbers, py::arg("counts"), py::arg("boundary"),
          py::arg("prime"), py::call_guard<py::gil_scoped_release>(),
          "Compute homology dimensions without storing cycle representatives.");
    py::class_<CubicalPair> pair_type(m, "CubicalPair");
#ifdef CHOMP_B_INTEGRAL
    bind_integral(m, rook, pair_type, matching, cubical);
#endif
    pair_type
        .def("matching", [](const CubicalPair& pair) {
            return CubicalMatching(pair);
        }, py::call_guard<py::gil_scoped_release>(), "Match the cubical pair with constant grade zero.")
        .def("matching", [](const CubicalPair& pair, const CellGrades& grades) {
            return CubicalMatching(pair, grades);
        }, py::arg("grades"), py::call_guard<py::gil_scoped_release>(),
           "Match equal-grade cells in the relative pair. Supply one grade per cell by degree.")
        .def_readonly("counts", &CubicalPair::counts)
        .def_readonly("boundary", &CubicalPair::boundary)
        .def_property_readonly("cells", [](const CubicalPair& pair) {
            std::vector<Keys> result(pair.cells.size());
            for (std::size_t d = 0; d < pair.cells.size(); ++d)
                for (const auto& cell : pair.cells[d])
                    result[d].emplace_back(cell.lower, cell.extent);
            return result;
        })
        .def("homology", [](const CubicalPair& pair, std::int64_t prime, const py::object& map) {
            return compute_homology(pair.counts, pair.boundary, prime, map);
        }, py::arg("prime"), py::arg("chain_map") = py::none())
        .def("betti_numbers", [](const CubicalPair& pair, std::int64_t prime) {
            return betti_numbers(pair.counts, pair.boundary, prime);
        }, py::arg("prime"), py::call_guard<py::gil_scoped_release>());
    m.def("cubical_pair", &cubical_pair, py::arg("dimension"), py::arg("cubes"),
          py::arg("relative") = Points{}, py::arg("max_cells") = 1000000,
          py::call_guard<py::gil_scoped_release>(),
          "Build ordinary relative chains from lower corners of unit cubes.");
    m.def("cubical_cell_pair", [](std::size_t dim, Keys cells, Keys relative, std::size_t limit) {
        return cubical_cell_pair(dim, as_cells(std::move(cells)), as_cells(std::move(relative)), limit);
    }, py::arg("dimension"), py::arg("cells"), py::arg("relative") = Keys{},
       py::arg("max_cells") = 1000000, py::call_guard<py::gil_scoped_release>(),
       "Build ordinary relative chains from (lower corner, extent mask) cell generators.");
    py::class_<RestrictedOrder>(m, "RestrictedOrder")
        .def_readonly("covers", &RestrictedOrder::covers)
        .def_readonly("rank", &RestrictedOrder::rank);
    py::class_<FlowComponents>(m, "FlowComponents")
        .def_readonly("grade", &FlowComponents::grade)
        .def_readonly("dag", &FlowComponents::dag)
        .def_readonly("recurrent", &FlowComponents::recurrent)
        .def("restrict", [](const FlowComponents& graph, const std::vector<bool>& retained) {
            return restrict_order(graph.dag, retained);
        }, py::arg("retained"), py::call_guard<py::gil_scoped_release>(),
           "Reduce reachability among selected grades, including paths via omitted grades.");
    m.def("flow_components", [](const Graph& adjacency, bool ascending) {
        return flow_components(adjacency, root_order(ascending));
    }, py::arg("adjacency"), py::arg("ascending") = false, py::call_guard<py::gil_scoped_release>(),
       "Condense ordered adjacency lists. Visit higher numbered roots first by default.");
    m.def("csr_components", &csr_components, py::arg("offsets").noconvert(),
          py::arg("targets").noconvert(), py::arg("ascending") = true,
          "Borrow contiguous int64 CSR vectors. Visit lower numbered roots first by default.");
    m.def("extend_minimum", [](const Graph& cofaces, const std::vector<std::int64_t>& top) {
        return extend_minimum(cofaces.size() + top.size(), top, [&](std::size_t x, auto visit) {
            for (auto y : cofaces[x]) visit(y);
        });
    }, py::arg("lower_cofaces"), py::arg("top_grades"), py::call_guard<py::gil_scoped_release>(),
       "Extend top grades to earlier cells in face-before-coface order.");
}
