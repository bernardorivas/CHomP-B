# CHomP-B

[![Tests](https://github.com/bernardorivas/CHomP-B/actions/workflows/ci.yml/badge.svg)](https://github.com/bernardorivas/CHomP-B/actions/workflows/ci.yml)

This experimental C++14 library computes flow components, cubical chains, homology, induced maps and filtered connection matrices. Version 0.4 adds filtered cubical Morse matching on DSGRN rook grids and ordinary cubical pairs. It has an optional Python interface. Exact integer routines use the header-only Boost.Multiprecision library. The graph and prime-field headers require only the standard library.

The [dependency graph](docs/dependencies.md) shows how DSGRN uses CHomP-B and how to analyze a cached CMGDB graph. The Python distribution is `chomp-b`, the import and C++ namespace are `chomp_b`, and the CMake package is `CHomPB`. DSGRN accepts the previous backend name `flow` as an alias for `chomp_b`.

See the [matching report and timings](docs/matching.md) for the algorithm, verification and performance of the new DSGRN backend.

Read the [integral homology report](docs/integral.md) for the torsion search and its limits, the [coefficient report](docs/coefficients.md) for prime-field results, the [graph implementation report](REPORT.md) for the first phase, the [compatibility study](docs/compatibility.md) for the mathematical conventions and the [PyCHomP regression notes](pychomp2/README.md) for two independent candidate patches.

## Relationship to CHomP

CHomP-B is an independent research library. It builds on the work of Shaun Harker and Marcio Gameiro on CHomP and PyCHomP. The [compatibility study](docs/compatibility.md) compares the cubical conventions and algorithms in [CMGDB’s copy of CHomP](https://github.com/bernardorivas/CMGDB/tree/00a94cde030b5fa1b5b893a24e818b168444cbf2/src/CMGDB/_cmgdb/include/chomp) and [PyCHomP 1.1.2](https://pypi.org/project/pychomp2/1.1.2/). CHomP-B builds independently of both.

The [MIT license](LICENSE) preserves the original copyright notices. The two proposed PyCHomP patches carry the [PyCHomP license](pychomp2/LICENSE).

## Get the source

Run the build commands below from the repository root.

```sh
git clone https://github.com/bernardorivas/CHomP-B.git
cd CHomP-B
```

## Standalone C++

Use CMake 3.18 or newer from this directory. Install Boost headers for the integer tests. Use `-DCHOMP_B_INTEGRAL=OFF` to build the other tests and Python routines without them.

```sh
cmake -S . -B build -DCMAKE_BUILD_TYPE=Release -DCMAKE_CXX_STANDARD=14
cmake --build build -j2
(cd build && ctest --output-on-failure)
cmake --install build --prefix "$PWD/build/prefix"
```

Point a consumer's `CMAKE_PREFIX_PATH` at that prefix, use `find_package(CHomPB CONFIG REQUIRED)` and link `CHomPB::chomp_b`. A header-only consumer can also add `include` to its include path directly.

```cpp
#include <chomp_b/Components.h>
#include <chomp_b/Order.h>

int main() {
    auto g = chomp_b::flow_components({{0}, {0}, {1, 2}});
    auto order = chomp_b::restrict_order(g.dag, g.recurrent);
    return order.covers[2].at(0) == 0 ? 0 : 1;
}
```

The path from component 2 to component 0 passes through the transient singleton 1. Restricting the order preserves this connection.

## Python

Install into an isolated environment. The extension is called `chomp_b` and can coexist with `pychomp`. The default build requires Boost headers. To omit the integer routines, pass `-Ccmake.define.CHOMP_B_INTEGRAL=OFF` to the installation command and skip the winding example.

```sh
python -m pip install . pytest
python -m pytest -q tests
python examples/winding.py
```

```python
import chomp_b

g = chomp_b.flow_components([[0], [0], [1, 2]])
assert g.grade == [0, 1, 2]
assert g.recurrent == [True, False, True]
assert g.restrict(g.recurrent).covers == [[], [], [0]]

# Two top intervals numbered 3 and 4 share vertex 1.
grades = chomp_b.extend_minimum([[3], [3, 4], [4]], [8, 2])
assert grades == [8, 2, 2, 8, 2]
```

For an existing cached CMGDB graph, call `chomp_b.csr_components(*map_graph.csr_view())`. The function borrows aligned, contiguous, one-dimensional NumPy arrays of native signed 64-bit integers. Offsets start at zero, never decrease and end at the number of targets. The function holds the GIL during traversal. Keep other writers away from both buffers until it returns. Returned attributes are Python copies. The two applications use the C++ headers directly and do not import this extension.

## Cubical Morse matching

Use `backend="chomp_b"` in a rebuilt DSGRN for the complete C++ rook and CHomP-B pipeline. DSGRN compiles the relevant headers into its extension. Its native graph and graded complex work with the adapters below without PyCHomP. To reuse the geometric matching across coefficient fields, build a transition graph and pass it to this library.

```python
import DSGRN as D
import chomp_b

stg = D.Blowup.CubicalBlowupGraph(num_thresholds=[1], labelling=[0, 0], backend="chomp_b")
model = chomp_b.rook_matching_from_graph(stg)
assert model.connection_matrix(2).counts == [2, 1]
assert model.connection_matrix(5).boundary[1] == [(0, 0, 1), (1, 0, 4)]
groups = model.integral_by_grade()
filtration = model.integral_filtration()
assert filtration.interval(min(groups), max(groups)).betti == [1, 0]
```

With an existing DSGRN graded complex use `chomp_b.rook_matching_from_dsgrn(graded)`. To supply the padded widths and top-cell grades directly, use `chomp_b.rook_matching(boxes, top_grades)`. Each constructor accepts `max_cells` with a default of one million padded cells. For a cubical pair use `pair.matching()` for constant grade zero or `pair.matching(grades)` for a filtration. The latter takes a list of grade lists in the order of `pair.cells`, one list per degree. The pair can include a relative subcomplex.

Each model records the critical grades in `grades` and one grade per geometric cancellation in `pair_grades`, indexed by the higher cell's degree. The prime-field connection matrix and the integral methods finish the reduction in the requested coefficients. Their reported invariants include grades with no critical cells. To inspect the original signed chains, use the direct constructors below. For representatives or induced maps on a cubical pair, use `pair.homology` with the original basis.

C++ callers construct [RookMatching](include/chomp_b/RookMatching.h) or [CubicalMatching](include/chomp_b/CubicalMatching.h) and call `model.connection_matrix(prime)`, `chomp_b::integral_by_grade(model)` or `chomp_b::IntegralFiltration(model)`. Include [IntegralFiltration.h](include/chomp_b/IntegralFiltration.h) for the integer methods.

## Integral homology

The following cellular chain data present the real projective plane. The boundary in degree two is multiplication by two. Each matrix is a list of signed integer triples in the order (row, column, coefficient).

```python
import chomp_b

h = chomp_b.integral_homology([1, 1, 1], [[], [], [(0, 0, 2)]])
assert h.betti == [1, 0, 0]
assert h.torsion == [[], [2], []]
assert h.betti_mod(2) == [1, 1, 1]
assert h.betti_mod(5) == [1, 0, 0]
assert chomp_b.smith_factors(2, 2, [(0, 0, 6), (1, 1, 10)]) == [2, 30]
```

For an ordinary cubical pair call `pair.integral_homology()`. For arbitrary cell grades use `chomp_b.integral_by_grade(grades, boundary)` or `chomp_b.integral_filtration(grades, boundary)`. Pass signed integer incidences before reducing coefficients modulo a prime. The [winding example](examples/winding.py) computes torsion on an ordinary pair and a filtration generated by top cells.

## Choosing coefficients

With DSGRN installed, build the signed complex once from a rook graph. This path starts from the ordered top-cell adjacency lists and does not require an earlier homology calculation. If you already have the third return value of `D.Blowup.ConleyMorseGraph`, call `chomp_b.rook_from_dsgrn(graded)` instead.

```python
import DSGRN as D
import chomp_b

stg = D.Blowup.CubicalBlowupGraph(
    num_thresholds=[1], labelling=[0, 0], backend="chomp_b"
)
chains = chomp_b.rook_from_graph(stg)
for p in (2, 3, 5):
    matrix = chains.connection_matrix(p)
    assert matrix.counts == [2, 1]
    print(p, matrix.grades, matrix.boundary[1])
```

This computes a filtered differential with the original component grades. The application still decides which components to display in its Morse graph. A changed basis can change individual entries of a connection matrix.

For the same signed chains the integral interface returns groups at every grade, including those with zero homology. Reuse the filtered model to query inclusive intervals.

```python
import DSGRN as D
import chomp_b

stg = D.Blowup.CubicalBlowupGraph(num_thresholds=[1], labelling=[0, 0], backend="chomp_b")
chains = chomp_b.rook_from_graph(stg)
local = chains.integral_by_grade()
model = chains.integral_filtration()
assert all(not any(h.torsion) for h in local.values())
assert model.interval(model.levels[0], model.levels[-1]).betti == [1, 0]
```

For ordinary cubical sets use lower corners of unit cubes. For generators of mixed dimensions use `cubical_cell_pair` with an extent bit mask. This example removes the two endpoints of an interval.

```python
import chomp_b

pair = chomp_b.cubical_cell_pair(1, [([0], 1)], relative=[([0], 0), ([1], 0)])
assert pair.betti_numbers(5) == [0, 1]
assert pair.homology(5, chain_map=[[], [(0, 0, -1)]]).induced_maps == [[], [[4]]]
```

The equivalent C++ entry points are in [Cubical.h](include/chomp_b/Cubical.h), [Homology.h](include/chomp_b/Homology.h), [Connection.h](include/chomp_b/Connection.h) and [RookComplex.h](include/chomp_b/RookComplex.h). The [coefficient report](docs/coefficients.md#interfaces) specifies the input layout, conventions and limits.

## Contracts

- [Components.h](include/chomp_b/Components.h) uses iterative Tarjan traversal. A row must give stable, constant-time access through `size()` and `begin()[i]`. Vertex IDs occupy the range from zero through the vertex count minus one. Use `for_each_component` for streaming. Its iterators expire when the callback returns. Members appear in stack pop order with the root last. A nontrivial component or a singleton with a self-loop is recurrent.
- `condense` also materializes the per-vertex grade, recurrence flags and the deduplicated component graph. All edges between components point to smaller grades. Adjacency lists default to descending roots for PyCHomP compatibility. The Python CSR entry point defaults to ascending roots for CMGDB. Both traverse a row from last to first. Matching numeric IDs requires matching both root order and row order.
- [Grading.h](include/chomp_b/Grading.h) expects faces before cofaces, with the graded top cells in a final block. Every lower cell must have at least one incident top cell. The supplied cofaces must cover its top star. Repeated cofaces are allowed. The grade of a lower cell is the minimum of its incident top-cell grades.
- [Order.h](include/chomp_b/Order.h) restricts reachability and computes the transitive reduction. The selection mask is indexed by grade. The returned covers and ranks keep those indices. Rank is the longest descending chain length in edges, with zero for a sink or an omitted grade.

## Both consumers

The integration suite checks the cubical conventions and runs the Python tests against both installed applications. For a fresh checkout, clone the tested [DSGRN](https://github.com/bernardorivas/DSGRN/tree/3cbdd01d7feebc7ed53174c4e0d885a54c40adef) and [CMGDB](https://github.com/bernardorivas/CMGDB/tree/00a94cde030b5fa1b5b893a24e818b168444cbf2) revisions alongside CHomP-B.

```sh
git clone https://github.com/bernardorivas/DSGRN.git ../DSGRN
git -C ../DSGRN switch --detach 3cbdd01d7feebc7ed53174c4e0d885a54c40adef
git clone https://github.com/bernardorivas/CMGDB.git ../CMGDB
git -C ../CMGDB switch --detach 00a94cde030b5fa1b5b893a24e818b168444cbf2
```

Use an activated Python 3.12 virtual environment with `uv`, the applications’ native build dependencies, Python development headers, a C++17 compiler and the Boost serialization and thread libraries.

```sh
uv pip install . '../DSGRN[pychomp]' ../CMGDB pybind11 pytest
cmake -S . -B build/integration -DCHOMP_B_INTEGRATION=ON -DCMAKE_BUILD_TYPE=Release -DPython_EXECUTABLE="$(command -v python)"
cmake --build build/integration -j2
(cd build/integration && ctest --output-on-failure)
```

The public CMGDB revision exposes cached graphs through `csr_view()`. The [experimental native adapter](REPORT.md#cmgdb) was tested in a separate local checkout. CMake adds the `compare_scc` test only when that checkout supplies `tests/cpp/test_shared_scc.cpp`.

The longer wall-label sweep checks scalar signs independently and compares multidimensional rook fields against the Python reference. The final command needs GNU `patch` and temporary build space. It leaves the installed package untouched.

```sh
python -B tools/check_wall_labels.py --extended
python -B tools/check_rook_fields.py --extended
python -B tools/check_network_torsion.py --extended
python -B tools/check_rook_torsion.py --networks --extended --compare-fields
python -B tools/check_rook_torsion.py --extended --compare-fields
python -B tools/check_rook_torsion.py --sample 500 --compare-fields
python -B pychomp2/check_candidates.py
```

## Updating the copies

This maintainer check requires the local CMGDB adapter. DSGRN carries the graph, grading, rook matching and prime-field headers. The adapter carries only the component traversal and its license. Edit the canonical headers here. Run `python tools/check_copies.py` to list differences. Run `python tools/check_copies.py --update` only when intending to replace the listed copies. The tool accepts `--dsgrn PATH` and `--cmgdb PATH` for other checkout locations. Rebuild the affected packages after updating their headers.
