# A shared C++ core for DSGRN and CMGDB

December 29, 2026

This report records the first phase of the project. Its defaults, benchmarks and CMGDB adapter describe the builds tested at that time. See the [dependency graph](docs/dependencies.md) for the current backends and public integrations.

The [second phase](docs/coefficients.md) adds prime-field homology, signed cubical pairs, induced maps and connection matrices. The [third phase](docs/integral.md) adds exact integral homology and a search for torsion in DSGRN.

The [fourth phase](docs/matching.md) adds filtered geometric matching to CHomP-B and measures the new `backend="chomp_b"` path in DSGRN against both earlier implementations.

**Recommendation.** Share the graph algorithms and the rule for extending cell grades. Keep geometry, pruning and homology conventions explicit in each application. The first shared implementation works in both projects. Retain the current defaults while the new path gets more use.

## What changed

The two applications already use different C++ implementations from the CHomP family. DSGRN builds its native rook-field pipeline against the headers packaged with pychomp2 1.1.2. CMGDB carries a separate [CHomP source tree](https://github.com/bernardorivas/CMGDB/tree/00a94cde030b5fa1b5b893a24e818b168444cbf2/src/CMGDB/_cmgdb/include/chomp) alongside its database and grid code. Installing a new Python binding alone would leave CMGDB's compiled algorithms unchanged.

I split the investigation into graph correctness, CMGDB integration and mathematical compatibility. The common implementation lives in [CHomP-B](README.md), an experimental library. It provides a C++14 header interface, an installable CMake target and an optional Python module. Both applications build independently with local copies of the relevant headers. A [consistency check](tools/check_copies.py) compares them byte for byte. No upstream package or release was changed.

| Operation | Shared implementation | Application responsibility |
|---|---|---|
| Strongly connected components | [Iterative Tarjan traversal](include/chomp_b/Components.h), component order, recurrence flags and optional condensation | Vertex numbering, neighbor order and access to stable rows |
| Grading | [Minimum over incident top cells](include/chomp_b/Grading.h) | Cell numbering, boundary identifications and cofaces covering the top star |
| Morse order | [Restriction of reachability and transitive reduction](include/chomp_b/Order.h) | Which components to retain and how to label them |
| Homology | Separate implementations | The coefficient field, differential, map, relative pair and reduction determine the result |

### DSGRN

Use the existing [native entry point](https://github.com/bernardorivas/DSGRN/blob/3cbdd01d7feebc7ed53174c4e0d885a54c40adef/native-conley-morse.md). For example, the isolated coordinate has no threshold. Its two outer faces point inward.

```python
import DSGRN as D

mg, stg, graded = D.Blowup.ConleyMorseGraph(
    num_thresholds=[0], labelling=[0], backend="cpp"
)
assert stg.wall_signs((0,)) == [(1, -1)]
assert [mg.vertex_label(v)[2] for v in mg.vertices()] == [(1, 0)]
```

The first phase used the Python implementation by default. The C++ path uses all three shared headers. DSGRN still constructs the rook field, excludes the fringe component, applies gradient or recurrence pruning and supplies the public labels. PyCHomP's C++ headers compute the connection matrix over the field with two elements. Python still prepares and returns application objects. Matching the reference grade numbers requires preserving the iteration order of the adjacency sets.

For a scalar interval, read the left and right signs in order across all physical boxes. Every change from positive to negative gives an attracting cell with ranks (1, 0). Each reverse change gives a repelling cell with ranks (0, 1) and arrows to the two neighboring attractors. This tests the one-dimensional result directly from the input signs. It includes changes inside an interval and across a threshold. Level 0 is excluded from this criterion because its coarser graph can merge these cells.

### CMGDB

The experiment added an optional adapter to [CMGDB’s graph traversal](https://github.com/bernardorivas/CMGDB/blob/00a94cde030b5fa1b5b893a24e818b168444cbf2/src/CMGDB/_cmgdb/include/database/GraphTheory.hpp) in a local checkout. Only that checkout supports `uv pip install . -Ccmake.define.CMGDB_USE_SHARED_SCC=ON`. The option defaults to `OFF`. The adapter streams components directly from cached 32-bit and 64-bit target arrays. It keeps all vertices in the topological order and root map. Only recurrent components become Morse sets. Ascending roots and reverse row traversal preserve CMGDB's identification and ordering of components.

A lazy map reuses a temporary row and may evaluate a user callback to regenerate it. The shared traversal can read a row again after returning from a child. Lazy graphs, graphs that abandon a cache at the edge limit and verbose builds therefore use the original traversal. Only that traversal updates the old SCC stack memory counters. The benchmark memory figures below are process measurements.

CMGDB continues to compute its own reachability, hierarchical refinement, index pairs and induced maps. The Python example using `csr_components(*map_graph.csr_view())` in the [guide](README.md#python) describes one graph. In an adaptive computation the returned graph alone need not encode the intermediate refinements. The direct comparison against the returned graph therefore uses uniform grids.

## Mathematical findings

The [compatibility study](docs/compatibility.md) gives the cell formulas, source locations and reproducible tests. Four examples determine where sharing is safe.

| Test | Verified result | Design implication |
|---|---|---|
| A 3 by 3 ring with the center removed | All 48 translated unit boundaries agreed modulo two. All 48 grades agreed with independent minima. Both Betti vectors were (1, 1, 0). | A geometric adapter can feed the same grading kernel. |
| Reflection of the ring | On the first homology group the identity and reflection give +1 and −1 over the field with five elements. They agree over the field with two elements. | Betti numbers cannot validate a map computation. |
| A square relative to its boundary | Both gave (0, 0, 1) for the relative group. The graded differential also connects the square to the boundary loop. | A degree-zero induced map and a degree −1 connection matrix answer different questions. |
| The real projective plane | The same integral chain data gave (1, 1, 1) over the field with two elements and (1, 0, 0) over the field with five. | The coefficient choice changes even the dimensions. |

There is also a geometric obstruction. An axis-zero edge starting at (1, 0) on a raw 2 by 2 grid ends at (0, 1) under PyCHomP's flattened wrap and at (0, 0) under CMGDB's independent periodic axes. A common incidence format will need an explicit boundary convention. A transfer between the two complexes should preserve coordinates, shape, multiplicities and integer signs before evaluation in either field.

## Verification

Tests used Linux, Python 3.12.16, GCC 15.2, Boost 1.90 and pychomp2 1.1.2. The source baselines were DSGRN `778e20d` with its existing local changes and CMGDB `00a94cd` (1.5.3+10). Applications were built into isolated locations. The [build guide](README.md#both-consumers) covers reproduction.

| Check | Result |
|---|---|
| DSGRN test suite | 252 passed before and after extraction. An existing invalid escape warning remains in `Query/Graph.py:68`. |
| CMGDB test suite | 1,210 passed before the change. 1,211 passed with the added callback test in each build, option off and on. Nine CUDA tests skipped in each build. Both wheel smoke tests passed. |
| CMGDB benchmark references | All 15 quick and 15 heavy scenarios passed with the option off and on. The largest had 8,388,608 boxes. |
| [Component oracle](tests/flow_tests.cpp) | All 66,067 directed graphs on up to four vertices, both root orders, 1,000 random multigraphs, dense and malformed inputs, and a 500,000-vertex chain and cycle passed. |
| [Order and grading oracle](tests/order_tests.cpp) | All 33,867 reverse-topological DAG and selection pairs through five grades passed. Additional checks cover a 100,000-grade path, cell incidence and invalid inputs. |
| [CMGDB native comparison](#cmgdb) (local adapter) | All 65,536 four-vertex directed graphs passed with both row orders and both target widths. Checks include component members, roots, visit order, reachability, random cases and a 100,000-vertex cycle. |
| Standalone library | The C++14 tests passed with strict warnings, AddressSanitizer and UndefinedBehaviorSanitizer. An independent CMake consumer linked the installed package. The Python extension built from a source distribution. All 25 Python tests and all five CTest targets passed with each CMGDB setting. |

Rebuilding from source archives exposed a missing test fixture. DSGRN's [source manifest](https://github.com/bernardorivas/DSGRN/blob/3cbdd01d7feebc7ed53174c4e0d885a54c40adef/MANIFEST.in) now includes the EMT network read by the parameter-geometry test. The unpacked archives contained byte-identical shared headers. With the archive builds installed in isolation, the DSGRN and CMGDB suites, the CMGDB wheel smoke test and the five integration targets passed again, with the same CUDA skips.

The [wall sweep](tools/check_wall_labels.py) enumerates independent signs on both sides of every interior wall, keeping all exterior faces inward. These are combinatorial inputs. Some assignments may have no realization by a particular regulatory network. The scalar check covered 5,461 labelings with zero through six thresholds, levels 1 through 4 and both pruning settings, for 43,688 native computations.

The multidimensional check covered 33,801 labelings at level 3 with both pruning settings. It used threshold counts `[0,0]`, `[0,1]`, `[1,0]`, `[1,1]`, `[1,2]`, `[2,1]` and each permutation of `[0,1,1]`. All 67,602 comparisons agreed on the rook graph, every cell grade, every connection-matrix grade and column, Morse labels and reduced edges. **All 111,290 scalar and multidimensional checks passed.**

## Performance

The streaming SCC traversal takes linear time in vertices plus edges and linear working storage in vertices for constant-time rows. It uses an explicit stack, so path length does not consume the C++ call stack. Materializing the condensation also stores its edges. The grade extension takes time proportional to the number of cells and coface visits. Order reduction can revisit paths from different retained grades and has no linear-time guarantee.

The table gives end-to-end median seconds and peak process memory in MB as reported by [CMGDB's benchmark driver](https://github.com/bernardorivas/CMGDB/blob/00a94cde030b5fa1b5b893a24e818b168444cbf2/benchmarks/benchmark.py). I ran the default build first and the shared build second with caching enabled, three repetitions each. All mathematical references passed.

| Scenario | Default seconds | Shared seconds | Default MB | Shared MB |
|---|---:|---:|---:|---:|
| `leslie2d_interval` | 0.72 | 0.64 | 118 | 118 |
| `product3d_uniform` | 0.62 | 0.59 | 80 | 80 |
| `leslie2d_python_batch` | 0.45 | 0.45 | 111 | 109 |
| `leslie3d_uniform_deep` | 9.86 | 9.56 | 1,141 | 1,137 |

The measured differences are small. Map evaluation accounts for much of the runtime in several scenarios. The fixed run order and small sample leave room for machine and cache effects. These measurements support keeping the option available. A general speedup and a change of default would need independent evidence.

To reproduce the comparisons, use separate environments with the two CMGDB builds. Run these commands from the CMGDB checkout in each environment. The benchmark data files remain unchanged.

```sh
python -m pytest -q tests
python tools/wheel_smoke_test.py
python benchmarks/benchmark.py --all --repeat 1
CMGDB_MAPGRAPH_CACHE=1 python benchmarks/benchmark.py --scenario leslie2d_interval --scenario product3d_uniform --scenario leslie2d_python_batch --scenario leslie3d_uniform_deep --repeat 3
```

## Separate PyCHomP defect

In an isolated process, bare ungraded cubical homology in pychomp2 1.1.2 segfaulted on a 2 by 2 grid. The specialized ungraded constructor leaves its critical-cell tables empty. A second issue permits asymmetric pairings at the fringe. DSGRN's graded connection-matrix path uses a different constructor.

The [two alternative patches](pychomp2/README.md) remain unapplied. Each passed 89 wrapped-grid homology cases, including independent boundary-rank checks, and matched 336 graded cases byte for byte. The generic patch is the smaller fix for the public homology factory. The direct patch also addresses callers of the specialized constructor and checks the matching involution. I would pursue the direct patch if the intended ungraded object is the full wrapped grid, with the generic path as an independent reference.

## Next steps proposed in the first phase

1. **Stabilize the shared graph interface.** Keep the header comparison and both consumer builds in the release checks. Measure traversal time and peak memory on repeated, interleaved runs of sparse, dense, deep and high-recurrence maps. Preserve callback counts and ordered results before considering a default change.
2. **Resolve the ungraded cubical contract.** Confirm the intended wrapped-grid semantics with the PyCHomP maintainers before proposing a patch. Retain separate regression cases for padded graded grids and full ungraded grids.
3. **Prototype an oriented cell adapter.** Translate one finite ordinary cubical pair using degree, lower corner, extent mask, boundary convention and signed integer incidences. Require the integral boundary to square to zero and check translation in both directions. Test periodic seams and degeneracies before extending the supported geometries.
4. **Compare algebra at a fixed field.** Start with relative homology and exact chain maps over one chosen field. Check representatives and induced maps up to basis change, plus graded connecting entries where applicable. Keep the projective plane and reflection as cases that detect accidental changes of field or sign.
5. **Decide where the shared code lives.** CHomP-B now has its own repository, an [installable CMake target](README.md#standalone-c) and an optional Python binding. Both applications retain independently buildable source distributions.
