# CHomP-B dependencies

![Application and library dependencies](dependencies.svg)

The arrows show which code each consumer uses. The graph focuses on the Conley–Morse computation. The [printable graph](dependencies.pdf) shows the same relationships.

## Three independent builds

| Repository | Responsibility | How CHomP-B enters the build |
|---|---|---|
| CHomP-B | C++14 headers, Python bindings, verification and benchmarks | Owns the [canonical headers](../include/chomp_b). Its standalone Python distribution is `chomp-b`. |
| DSGRN | Networks, parameters, wall labels, rook rules, pruning and public graph objects | Compiles [eight copied headers](../../DSGRN/src/DSGRN/_dsgrn/include/chomp_b) into its extension. |
| CMGDB | Enclosures, grids, graph decomposition, index pairs and induced maps | Compiles [Components.h](../../CMGDB/src/CMGDB/_cmgdb/include/chomp_b/Components.h) for cached graphs when `CMGDB_USE_SHARED_SCC=ON`. The default is off. |

Both applications build from their own source distributions. Neither needs `pip install chomp-b`. The [copy checker](../tools/check_copies.py) verifies all nine header copies and CMGDB's license copy. From this repository run `python tools/check_copies.py` when the three repositories are siblings. The [build guide](../README.md#both-consumers) gives the integration tests.

## What DSGRN uses

[ConleyMorseGraph](../../DSGRN/src/DSGRN/Blowup/ComputeMorseGraph.py) accepts a parameter or raw wall labels. With no backend specified, DSGRN uses `chomp_b` without PyCHomP and `python` with it. Both native backends use the same [rook rules](../../DSGRN/src/DSGRN/_dsgrn/include/Phase/RookFieldMap.hpp), CHomP-B component traversal and order reduction, and DSGRN pruning.

- `backend="python"` constructs the graph in Python and invokes PyCHomP's grading and connection matrix routines.
- `backend="cpp"` uses PyCHomP's C++ connection matrix, directly if the headers were present at build time or through PyCHomP's extension otherwise.
- `backend="chomp_b"` uses CHomP-B for the filtered cubical matching and prime-field reduction. `backend="flow"` is a compatibility alias. The `prime` argument controls the ranks displayed on the graph. Use the standalone `chomp_b` module for integral homology.

The [build](../../DSGRN/pyproject.toml) and [base installation](../../DSGRN/setup.py) have no PyCHomP requirement. In `chomp_b`, the [native graph](../../DSGRN/src/DSGRN/_dsgrn/RookGraphViews.cpp) stays in C++ from rook construction through [component traversal and matching](../../DSGRN/src/DSGRN/_dsgrn/include/Dynamics/RookConleyMorse.hpp). The [cubical objects](../../DSGRN/src/DSGRN/_dsgrn/RookCubical.cpp) provide the padded grid and grading. Query functions and both JSON formats also work without PyCHomP.

Install `DSGRN[pychomp]` for the reference backends, `DSGRN.BlowupGraph`, `DSGRN.SubdomainGraph` and explicit conversions such as `DSGRN.Blowup.as_pychomp(graded)`. The optional dependency is `pychomp2==1.1.2`.

## What CMGDB uses

CMGDB carries [its own CHomP](../../CMGDB/src/CMGDB/_cmgdb/include/chomp) for relative homology and induced maps. The [optional adapter](../../CMGDB/src/CMGDB/_cmgdb/include/database/GraphTheory.hpp) shares only strongly connected component traversal. Lazy graphs, abandoned caches and verbose builds use the original traversal. CMGDB has no PyCHomP dependency.

## Inside CHomP-B

The graph below shows direct includes among CHomP-B headers. Graph traversal, minimum grading and order reduction are independent. The C++ core uses the standard library. The integer headers additionally use Boost.Multiprecision. The [Python extension](../python/bindings.cpp) uses pybind11 and NumPy. It can accept DSGRN objects through adapters without importing either application.

```mermaid
flowchart TD
    Components
    Grading
    Order
    RookComplex --> RookGrid
    RookMatching --> RookGrid
    RookMatching --> Matching
    CubicalMatching --> Cubical
    CubicalMatching --> Matching
    Matching --> Connection
    Connection --> Homology
    IntegralFiltration --> RookMatching
    IntegralFiltration --> Integral
    Integral --> Connection
    Integral --> Boost["Boost.Multiprecision"]
```

The CMake package is `CHomPB`, the exported target is `CHomPB::chomp_b`, and C++ clients include headers such as `<chomp_b/RookMatching.h>`. Set `CHOMP_B_INTEGRAL=OFF` to omit the integer bindings and tests.
