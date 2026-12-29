# Filtered cubical Morse matching

CHomP-B 0.4.0, December 29, 2026

## Native objects and end-to-end timings

The five-node cycle took **9.97 ms** with the native `chomp_b` backend, **1.69×** faster than the same backend with PyCHomP return objects at DSGRN commit `5db3047`. The reference Python backend took 930.62 ms and the direct C++ PyCHomP backend took 48.05 ms. The new backend was 93.36× and 4.82× faster on this example, respectively.

| Network | Python | cpp with headers | Previous chomp_b | Native chomp_b | Previous / native |
|---|---:|---:|---:|---:|---:|
| Self-activation | 0.2611 | 0.0510 | 0.0367 | 0.0187 | 1.96× |
| Two-node cycle | 1.4234 | 0.1159 | 0.0726 | 0.0378 | 1.92× |
| Three-node cycle | 11.0496 | 0.6538 | 0.3793 | 0.2263 | 1.68× |
| Two-node cycle with terminal readout | 12.0117 | 0.7075 | 0.3976 | 0.2314 | 1.72× |
| Four-node cycle | 99.1457 | 4.7702 | 2.1844 | 1.1874 | 1.84× |
| Five-node cycle | 930.6244 | 48.0514 | 16.8606 | 9.9677 | 1.69× |

The table reports median milliseconds per call, including creating and releasing the return objects. Each build ran six batches, one for each permutation of the three backends. The builds ran separately, pinned to logical CPU 3 of an Intel Core i9-9900K under WSL2 with Python 3.12.16. Each case uses parameter zero, level 3, gradient pruning, characteristic two and `sink_threshold="none"`. The parameter is prepared before timing. Wall time depends on the grid, CPU load and grading. The native API defers allocating Python adjacency dictionaries and evaluating individual lower-cell grades until requested. The timings exclude subsequent inspection.

The median peak process memory for the five-node case fell from 134.52 to 128.12 MiB in three fresh processes per build. The median increase above the pre-call peak fell from 11.88 to 6.00 MiB.

The `cpp` column uses the headers from PyCHomP 1.1.2 at build time. A separate isolated wheel with PyCHomP installed afterward took 252.34 ms for `cpp` and 9.65 ms for `chomp_b` on the same five-node case. The isolated wheel accesses PyCHomP's compiled connection matrix through its Python API and uses its on-demand grading. For direct C++ timings, install `setuptools wheel cmake pybind11 pychomp2==1.1.2` in the build environment and use `python -m pip install --no-build-isolation ../DSGRN`.

The [new timing samples](native-objects-benchmark.json) include all three builds. The [benchmark driver](../tools/benchmark_rook.py) checks graph and grade agreement before timing. The [dependency diagram](dependencies.md) shows the optional PyCHomP path.

## Earlier benchmark with PyCHomP return objects

The archived timing data retain the original package and backend identifiers. The table uses the current name `chomp_b` for the backend recorded as `flow`.

### Complete graph timings

The table gives median milliseconds per call to `D.Blowup.ConleyMorseGraph(parameter, backend=...)` over six batches. The last two columns divide the other backend's median by the `chomp_b` median. The computation includes building the public Python return objects and discarding each result.

| Network | Python | cpp | chomp_b | Python / chomp_b | cpp / chomp_b |
|---|---:|---:|---:|---:|---:|
| Self-activation | 0.2594 | 0.0482 | 0.0357 | 7.26× | 1.35× |
| Two-node cycle | 1.4442 | 0.1220 | 0.0728 | 19.84× | 1.68× |
| Three-node cycle | 10.9615 | 0.6445 | 0.3731 | 29.38× | 1.73× |
| Two-node cycle with terminal readout | 12.1822 | 0.7229 | 0.4049 | 30.09× | 1.79× |
| Four-node cycle | 97.6267 | 5.0526 | 2.3231 | 42.02× | 2.17× |
| Five-node cycle | 906.8076 | 50.6944 | 18.9246 | 47.92× | 2.68× |

The [raw samples](matching-benchmark.json) include the network specifications, batch sizes and package versions. All runs used parameter zero, level 3, gradient pruning, characteristic two and `sink_threshold="none"`. The parameter was constructed before timing. The [driver](../tools/benchmark_rook.py) checks parity before timing and runs the six permutations of backend order once each. On the five-node case the six measurements ranged from 17.88 to 23.31 ms for `chomp_b` and 47.22 to 75.94 ms for `cpp`. Runtime depends on the actual grading, critical cells, gradient paths and graph size. Six examples give limited evidence about other networks.

For the five-node cycle the median peak resident set size over three fresh processes was 144.43 MiB for Python, 138.73 MiB for `cpp` and 140.21 MiB for `chomp_b`. The respective median increases over each process's high-water mark after import and parameter construction were 12.12, 6.50 and 7.88 MiB. These values include the interpreter and imported libraries. The increases depend on allocator reuse.

## Construction and reduction from top grades

The second comparison starts with the same padded widths and top grades in both runs. The direct path materializes signed incidences with `rook_complex`. The matched path uses `rook_matching`. Each timed call constructs a fresh model and computes a connection matrix over a prime field or an integral filtration over the integers. The integral timing excludes subsequent interval queries and Smith reductions. This table gives the five-node medians in milliseconds.

| Coefficients | Direct | Matched | Direct / matched |
|---|---:|---:|---:|
| Modulo 2 | 120.8130 | 5.3694 | 22.50× |
| Modulo 3 | 126.2773 | 5.4476 | 23.18× |
| Modulo 5 | 137.1727 | 5.6132 | 24.44× |
| Integers | 519.7414 | 10.3709 | 50.12× |

The padded complex has 248,832 cells. Removing the fringe leaves 161,051 ordinary cells. Matching cancels 80,171 pairs and leaves 709 critical cells, with counts (84, 231, 241, 120, 30, 3) by degree. The remaining algebra operates on their projected boundaries. The direct approach remains useful for inspecting original chains and for small inputs. For example, on scalar self-activation the two modulo-two construction and reduction times were both about 3 microseconds.

## Construction and correctness

The [rook grid](../include/chomp_b/RookGrid.h) extends grades by the minimum on incident top cells. A split along any collapsed axis suffices. The two cofaces cover the top star. The left offset wraps in the flattened block, including across coordinate boundaries. Only after extending grades do we exclude cells with extent along a right-fringe coordinate. On the remaining rectangular complex every face is ordinary. The lower face on the first active axis has coefficient +1, and the signs alternate along active axes.

The [rook matching](../include/chomp_b/RookMatching.h) processes axes in increasing order. For each axis it pairs an available cell with the available coface with the same lower corner and one additional active axis whenever their grades agree. Candidates within an axis are disjoint. The [ordinary pair adapter](../include/chomp_b/CubicalMatching.h) makes the same choices among the retained cells of a cubical pair. It accepts a filtration on those cells or constant grade zero. A manually constructed C++ pair must represent a valid cubical quotient.

To check acyclicity, orient unmatched edges downward and matched edges upward in the face diagram. Along a directed path the lower corner can only increase coordinatewise, and grade can only decrease. A cycle must preserve both. It must alternate upward and downward steps because two upward steps cannot be consecutive and the cycle has as many upward steps as downward steps. Choose the smallest axis toggled in the cycle. A downward step on that axis has both endpoints paired along strictly later axes in the cycle. The two endpoints were free when the algorithm considered the chosen axis, at the same grade and corner. They would have been paired then, contradicting the downward orientation.

The [projection](../include/chomp_b/Matching.h) traces the boundary of each critical cell. A matched higher cell projects to zero. If a lower cell x is matched with y and its incidence in the boundary of y is e, replace x by the other terms of that boundary multiplied by −1/e. This enforces the relation that the boundary of y projects to zero. Acyclicity gives a triangular order for these unit eliminations. An iterative traversal finds the reachable dependencies, then reverse postorder accumulates contributions before expanding each cell. Distinct paths can cancel. Modulo two the accumulation uses XOR. Other primes use signed modular addition and the integral path uses arbitrary-precision integers.

Each pair has equal grade and unit incidence. The corresponding elementary basis changes preserve every sublevel, so the cancellation restricts to every interval quotient. The prime-field algorithm finishes any remaining same-grade elimination and includes zero Betti vectors for grades lost entirely to matching. The [integer algorithm](../include/chomp_b/IntegralFiltration.h) restores one unit Smith factor in the source degree for each removed pair in a queried interval. This recovers the original boundary ranks and invariant factors. The choice of critical cells and bases can change individual matrix entries.

The rook construction uses linear storage in the padded cell count before residual algebra. Each axis pass takes linear time in that count. Projection may revisit the same gradient paths for different critical columns. The residual differential can become dense. For ordinary pairs the full relative chains already exist when matching begins. Use the original pair for cycle representatives and induced endomorphisms. The reduced models provide connection matrices, local groups and intervals.

## Verification

- All 263 DSGRN tests and 220 CHomP-B Python tests passed, as did all 12 CTest targets including CMGDB comparisons. The nine native tests passed under AddressSanitizer and UndefinedBehaviorSanitizer. A separate C++14 application consumed the installed CMake package. With integer support disabled, 162 Python tests passed and 58 were skipped.
- The [wall sweep](../tools/check_wall_labels.py) checked 111,290 combinations of labels, level and pruning. The [field sweep](../tools/check_rook_fields.py) compared direct and matched reductions on 39,294 labelings and 367,408 intervals over each of the three primes. The modulo-two results agreed with PyCHomP.
- The [network sweep](../tools/check_network_torsion.py) compared 982,289 grade instances in 2,170 parameters from 32 networks. It checked per-grade Betti vectors, the graph's displayed ranks, integral free ranks and complete Smith factors. The [network selection](integral.md#what-the-search-establishes) includes sampled parameter sets.
- The [rook tests](../tests/test_rook_matching.py) and [ordinary pair tests](../tests/test_cubical_matching.py) check signed connections, relative cells, filtration intervals and inclusion ranks. The [winding example](../examples/winding.py) retains its order-two torsion after matching. Native tests cover a [100,000-position path](../tests/rook_matching_tests.cpp) and [all 81 assignments of four squares](../tests/cubical_matching_tests.cpp) to the exterior, the relative set or its complement in the pair.

## Reproduction

Use the [build instructions](../README.md#both-consumers) with rebuilt local sources. These measurements used one logical CPU on an Intel Core i9-9900K, Linux under WSL2, GCC 15.2, Python 3.12.16, PyCHomP 1.1.2 and the local DSGRN 1.10.0 checkout. From the CHomP-B directory run the following commands, choosing an available CPU. The JSON option requires a new output path.

```sh
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MPLBACKEND=Agg
taskset -c 3 python tools/benchmark_rook.py --algebra --json timings.json
for backend in cpp chomp_b python; do
    for run in 1 2 3; do
        taskset -c 3 python tools/benchmark_rook.py --case 6 --memory "$backend" --json "memory-$backend-$run.json"
    done
done
```

The archived JSON combines the timing file with the single-case records from the nine memory runs under the key `memory`.
