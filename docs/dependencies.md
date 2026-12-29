# CHomP-B dependencies

![Application and library dependencies](dependencies.svg)

The arrows show which code each consumer uses. The graph focuses on the Conley–Morse computation. The [printable graph](dependencies.pdf) shows the same relationships.

## Three independent builds

| Repository | Responsibility | How CHomP-B enters the build |
|---|---|---|
| CHomP-B | C++14 headers, Python bindings, verification and benchmarks | Owns the [canonical headers](../include/chomp_b). Its standalone Python distribution is `chomp-b`. |
| DSGRN | Networks, parameters, wall labels, rook rules, pruning and public graph objects | Compiles [eight copied headers](https://github.com/bernardorivas/DSGRN/tree/3cbdd01d7feebc7ed53174c4e0d885a54c40adef/src/DSGRN/_dsgrn/include/chomp_b) into its extension. |
| CMGDB | Enclosures, grids, graph decomposition, index pairs and induced maps | The public build exports cached graphs through `csr_view()`. A local adapter additionally compiles [Components.h](../include/chomp_b/Components.h) when `CMGDB_USE_SHARED_SCC=ON`. |

Both applications build from their own source distributions. Neither needs `pip install chomp-b`. The [build guide](../README.md#both-consumers) gives the public revisions and integration tests. With the local CMGDB adapter, the [copy checker](../tools/check_copies.py) also verifies all nine header copies and CMGDB's license copy.

## What DSGRN uses

[ConleyMorseGraph](https://github.com/bernardorivas/DSGRN/blob/3cbdd01d7feebc7ed53174c4e0d885a54c40adef/src/DSGRN/Blowup/ComputeMorseGraph.py) accepts a parameter or raw wall labels. With no backend specified, DSGRN uses `chomp_b` without PyCHomP and `python` with it. Both native backends use the same [rook rules](https://github.com/bernardorivas/DSGRN/blob/3cbdd01d7feebc7ed53174c4e0d885a54c40adef/src/DSGRN/_dsgrn/include/Phase/RookFieldMap.hpp), CHomP-B component traversal and order reduction, and DSGRN pruning.

- `backend="python"` constructs the graph in Python and invokes PyCHomP's grading and connection matrix routines.
- `backend="cpp"` uses PyCHomP's C++ connection matrix, directly if the headers were present at build time or through PyCHomP's extension otherwise.
- `backend="chomp_b"` uses CHomP-B for the filtered cubical matching and prime-field reduction. `backend="flow"` is a compatibility alias. The `prime` argument controls the ranks displayed on the graph. Use the standalone `chomp_b` module for integral homology.

The [build](https://github.com/bernardorivas/DSGRN/blob/3cbdd01d7feebc7ed53174c4e0d885a54c40adef/pyproject.toml) and [base installation](https://github.com/bernardorivas/DSGRN/blob/3cbdd01d7feebc7ed53174c4e0d885a54c40adef/setup.py) have no PyCHomP requirement. In `chomp_b`, the [native graph](https://github.com/bernardorivas/DSGRN/blob/3cbdd01d7feebc7ed53174c4e0d885a54c40adef/src/DSGRN/_dsgrn/RookGraphViews.cpp) stays in C++ from rook construction through [component traversal and matching](https://github.com/bernardorivas/DSGRN/blob/3cbdd01d7feebc7ed53174c4e0d885a54c40adef/src/DSGRN/_dsgrn/include/Dynamics/RookConleyMorse.hpp). The [cubical objects](https://github.com/bernardorivas/DSGRN/blob/3cbdd01d7feebc7ed53174c4e0d885a54c40adef/src/DSGRN/_dsgrn/RookCubical.cpp) provide the padded grid and grading. Query functions and both JSON formats also work without PyCHomP.

Install `DSGRN[pychomp]` for the reference backends, `DSGRN.BlowupGraph`, `DSGRN.SubdomainGraph` and explicit conversions such as `DSGRN.Blowup.as_pychomp(graded)`. The optional dependency is `pychomp2==1.1.2`.

## What CMGDB uses

CMGDB carries [its own CHomP](https://github.com/bernardorivas/CMGDB/tree/00a94cde030b5fa1b5b893a24e818b168444cbf2/src/CMGDB/_cmgdb/include/chomp) for relative homology and induced maps. Its [graph traversal](https://github.com/bernardorivas/CMGDB/blob/00a94cde030b5fa1b5b893a24e818b168444cbf2/src/CMGDB/_cmgdb/include/database/GraphTheory.hpp) runs independently of CHomP-B and PyCHomP. To analyze an existing cached graph in Python, call `chomp_b.csr_components(*map_graph.csr_view())`.

The dashed arrow from CMGDB shows the [local C++ adapter](../REPORT.md#cmgdb). This experiment shares only the traversal of strongly connected components in cached graphs. Lazy graphs, abandoned caches and verbose builds use the original traversal.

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
