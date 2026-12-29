// CHomP-B. MIT license. See LICENSE.
#include <chomp_b/CubicalMatching.h>
#include <chomp_b/IntegralFiltration.h>
#include <chomp_b/RookComplex.h>

#include <pybind11/pybind11.h>
#include <pybind11/stl.h>

namespace py = pybind11;
namespace {
using namespace chomp_b;

// Hexadecimal conversion avoids Python's decimal digit limit on large
// factors. No coefficient is narrowed to a native machine integer.
py::int_ as_integer(const IntegerCoefficient& value) {
    auto digits = integral_detail::positive(value).str(0, std::ios_base::hex);
    if (value < 0) digits.insert(digits.begin(), '-');
    auto* result = PyLong_FromString(digits.c_str(), nullptr, 16);
    if (!result) throw py::error_already_set();
    return py::reinterpret_steal<py::int_>(result);
}

py::list as_list(const SmithFactors& factors) {
    py::list result;
    for (const auto& value : factors) result.append(as_integer(value));
    return result;
}

py::list by_degree(const std::vector<SmithFactors>& factors) {
    py::list result;
    for (const auto& row : factors) result.append(as_list(row));
    return result;
}

template<class Model>
void bind_matched_integral(py::class_<Model>& matching) {
    matching.def("integral_by_grade", [](const Model& match) {
        return integral_by_grade(match);
    }, py::call_guard<py::gil_scoped_release>());
    matching.def("integral_filtration", [](const Model& match) {
        return IntegralFiltration(match);
    }, py::call_guard<py::gil_scoped_release>());
}
} // namespace

void bind_integral(py::module_& m, py::class_<chomp_b::RookComplex>& rook,
                   py::class_<chomp_b::CubicalPair>& pair_type,
                   py::class_<chomp_b::RookMatching>& matching,
                   py::class_<chomp_b::CubicalMatching>& cubical) {
    using namespace chomp_b;
    py::class_<IntegralHomology>(m, "IntegralHomology")
        .def_readonly("betti", &IntegralHomology::betti)
        .def_readonly("boundary_ranks", &IntegralHomology::boundary_ranks)
        .def_property_readonly("torsion", [](const IntegralHomology& h) {
            return by_degree(h.torsion);
        })
        .def_property_readonly("smith_factors", [](const IntegralHomology& h) {
            return by_degree(h.smith_factors);
        })
        .def("betti_mod", &IntegralHomology::betti_mod, py::arg("prime"),
             py::call_guard<py::gil_scoped_release>(),
             "Recover the Betti numbers over a prime field by universal coefficients.");

    m.def("smith_factors", [](std::size_t rows, std::size_t columns,
                              const ChainEntries::value_type& entries) {
        SmithFactors result;
        {
            py::gil_scoped_release release;
            result = smith_factors(rows, columns, entries);
        }
        return as_list(result);
    }, py::arg("rows"), py::arg("columns"), py::arg("entries"),
       "Positive nonzero Smith diagonal of an integer matrix, including ones.");
    m.def("integral_homology", &integral_homology, py::arg("counts"), py::arg("boundary"),
          py::call_guard<py::gil_scoped_release>(),
          "Compute free ranks and torsion invariant factors over the integers.");
    m.def("integral_by_grade", [](const CellGrades& grades, const ChainEntries& boundary) {
        return integral_by_grade(grades, boundary);
    }, py::arg("grades"), py::arg("boundary"),
          py::call_guard<py::gil_scoped_release>(),
          "Compute integral relative homology at each filtration grade.");
    pair_type.def("integral_homology", [](const CubicalPair& pair) {
        return integral_homology(pair.counts, pair.boundary);
    }, py::call_guard<py::gil_scoped_release>());
    rook.def("integral_by_grade", [](const RookComplex& cells) {
        return integral_by_grade(cells.grades, cells.boundary);
    }, py::call_guard<py::gil_scoped_release>());

    py::class_<IntegralFiltration>(m, "IntegralFiltration")
        .def_property_readonly("grades", &IntegralFiltration::grades)
        .def_property_readonly("levels", &IntegralFiltration::levels)
        .def_property_readonly("active_grades", &IntegralFiltration::active_grades)
        .def_property_readonly("boundary", [](const IntegralFiltration& model) {
            py::list matrices;
            for (const auto& matrix : model.boundary_columns()) {
                py::list terms;
                for (const auto& col : matrix)
                    for (const auto& entry : col.second)
                        terms.append(py::make_tuple(entry.first, col.first, as_integer(entry.second)));
                matrices.append(terms);
            }
            return matrices;
        })
        .def("interval", &IntegralFiltration::interval, py::arg("lower"), py::arg("upper"),
             py::call_guard<py::gil_scoped_release>(),
             "Integral homology of the inclusive interval, with original boundary ranks and Smith factors.");
    m.def("integral_filtration", [](const CellGrades& grades, const ChainEntries& entries) {
        return IntegralFiltration(grades, entries);
    }, py::arg("grades"), py::arg("boundary"), py::call_guard<py::gil_scoped_release>(),
       "Cancel equal-grade unit pairs over Z for repeated interval queries.");
    rook.def("integral_filtration", [](const RookComplex& cells) {
        return IntegralFiltration(cells.grades, cells.boundary);
    }, py::call_guard<py::gil_scoped_release>());
    bind_matched_integral(matching);
    bind_matched_integral(cubical);
}
