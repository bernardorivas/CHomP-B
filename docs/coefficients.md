# When the coefficient field matters

CHomP-B 0.2.0, December 29, 2026

The [integral follow-up](integral.md) computes the actual torsion groups and extends the field independence result to two-dimensional cubical interval quotients.

**For one-dimensional DSGRN wall labels, changing the prime preserves all interval Betti numbers.** The signed connecting coefficients can still differ. In higher dimensions even the ranks can change. The new routines let us compare fields on the same signed chains, while DSGRN and CMGDB retain their existing defaults.

## Three distinct questions

**Does a component exist?** Strongly connected components, recurrence, the condensation graph and reachability use only the edges. Changing coefficients cannot affect them. A subsequent rule that selects or annotates components using homology can depend on the field.

**Do Betti numbers change?** For a finite free integral chain complex, write \(r_d\) for the free rank of integral homology in degree \(d\) and \(t_d(p)\) for the number of cyclic torsion summands whose orders are divisible by \(p\). Then

\[
\dim H_d(C;\mathbb F_p)=r_d+t_d(p)+t_{d-1}(p).
\]

This follows by applying the [universal coefficient theorem for homology, Hatcher, §3.A](https://pi.math.cornell.edu/~hatcher/AT/ATch3.4.pdf#page=4) to the cyclic decomposition. It applies to relative cellular chain complexes as well. Extending a prime field without changing its characteristic preserves matrix ranks, since a nonzero minor remains nonzero. Testing several primes cannot exclude torsion at an untested prime.

For a one-dimensional cubical pair, the only possible nonzero boundary is the vertex-edge incidence matrix with some rows and columns deleted. Every square minor has determinant \(0\) or \(\pm1\). If a column has at most one nonzero entry, expand along it and use induction. Otherwise every column contains both opposite unit signs, so the rows sum to zero. Thus all ranks are independent of the field. This also covers any interval quotient of the scalar rook filtration, including a coordinate with no threshold.

**Does the map or differential change?** A reflection of the cubical ring acts by \(-1\) on its first homology. Over \(\mathbb F_2\) this equals the identity. Over \(\mathbb F_5\) it is 4, and the corresponding shift polynomials for reflection and identity are \(x+1\) and \(x-1\). The [ring test](../tests/test_cubical_maps.py) verifies this against CMGDB. For the bistable scalar rook graph, the repeller has boundary \((1,-1)^T\) in our chosen bases. Its two nonzero entries remain present in every field, but their relative signs disappear modulo two. Coefficients of a particular connection matrix depend on bases and cancellation choices.

## A cubical example in three dimensions

Run `python examples/winding.py` from the project directory. The [construction](../examples/winding.py) extrudes a square annulus by one unit to make a solid torus \(X\). Inside it, the edge loop \(A\) follows two concentric squares joined by a crossing with one path elevated. The [test](../tests/test_winding.py) traverses the loop and counts two oriented crossings of a cut. Both \(A\) and \(X\) have the homology of a circle. In compatible bases the inclusion on \(H_1\) is multiplication by 2.

The exact sequence of the pair reduces to

\[
0\longrightarrow H_2(X,A;k)\longrightarrow k
\xrightarrow{\;\times 2\;} k\longrightarrow H_1(X,A;k)\longrightarrow 0.
\]

Over characteristic two the middle map vanishes. Over any odd prime it is invertible. The relative complex has 52 vertices, 164 edges, 144 squares and 32 cubes.

| Field | Relative Betti numbers in degrees 0 through 3 | Independent check |
|---|---|---|
| \(\mathbb F_2\) | (0, 1, 1, 0) | PyCHomP graded reduction on a padded grid |
| \(\mathbb F_3\) | (0, 0, 0, 0) | Exact sequence |
| \(\mathbb F_5\) | (0, 0, 0, 0) | CMGDB identity chain map |
| \(\mathbb F_7\) | (0, 0, 0, 0) | Exact sequence |

This is a cubical pair constructed to demonstrate the effect. Its realization as a DSGRN Morse set has not been established.

## DSGRN results

The [field sweep](../tools/check_rook_fields.py) enumerated 39,294 combinatorial wall labelings at level 3. It included zero through six scalar thresholds, two-dimensional counts (0,0), (0,1), (1,0), (0,2), (2,0), (1,1), (1,2), (2,1), and all three permutations of (0,1,1). Both one-sided signs at each interior wall vary independently and exterior faces point inward. These inputs need not all arise from regulatory networks.

For every labeling, I compared the reconstructed nonfringe grades with the DSGRN graded complex. For the reduced differentials I computed the homology of every quotient \(F_b/F_{<a}\) with endpoints among surviving grades. This avoids comparing individual matrix columns in different bases. The direct rook-graph path agreed with PyCHomP over \(\mathbb F_2\) on **367,408 intervals**. Repeating the computation over \(\mathbb F_3\) and \(\mathbb F_5\) gave the same interval dimensions throughout. The path starting from DSGRN's existing graded result gave the same totals.

The [network tests](../tests/test_rook_coefficients.py) separately compared 11 retained grades from five networks, including an isolated node, self-activation, positive and negative feedback and a three-node cycle. Each agreed across the three primes. This is evidence for the examples tested. In dimensions above one the sweep gives no general proof of field independence.

## Interfaces

All algorithms are implemented in C++14. The [Python guide](../README.md#choosing-coefficients) shows both the direct rook graph and relative cell interfaces.

- [Cubical.h](../include/chomp_b/Cubical.h) generates signed chains of an ordinary cubical pair. A cell consists of its integer lower corner and an extent mask with bit zero for axis zero. The lower face of the first active axis has coefficient \(+1\), its upper face has coefficient \(-1\), and signs alternate over active axes. The two generator sets are closed under faces before quotienting. Masks support up to 64 axes. The default cell limit of one million applies to the entire ambient closure before subtraction.
- [Homology.h](../include/chomp_b/Homology.h) takes a count per degree and signed 64-bit integer triples (row, column, coefficient) grouped by degree. The degree-zero boundary list is empty. Indices are local to their degree. Repeated entries add. The modulus must be a prime from 2 through 2,147,483,647. Validation of the boundary square and the optional endomorphism's chain equation occurs in that field. This does not establish the same identities over the integers.
- The rank-only function skips generator lifts. Full homology returns boundary ranks and sparse representative cycles in the original basis. If a map is supplied, its induced columns are expressed in those cycle classes. Sparse vectors use (index, residue) pairs. Residues lie in the range from zero through \(p-1\). The Python property `induced_maps` materializes dense square matrices by degree. Use `induced_columns` when ranks are large. This computes the induced map. CMGDB still handles shift-class normalization.
- [Connection.h](../include/chomp_b/Connection.h) takes cell grades by degree and the same boundary layout. It checks that the boundary preserves sublevels and cancels only equal-grade pivots. The result contains the reduced grades, counts and signed residues of a strictly grade-decreasing differential. `betti_by_grade` includes input grades that reduce to zero. This implements an integer-indexed filtration. It does not infer an independent partial order from a linear extension.
- [RookComplex.h](../include/chomp_b/RookComplex.h) grades the entire padded complex using PyCHomP's flattened wrap, then retains the ordinary subcomplex after removing cells that extend across the right fringe. Boundary vertices remain. The default limit counts one million padded cells including the fringe. The direct graph adapter preserves neighbor iteration order and computes component grades in C++. The adapter for an existing graded result reads only its top grades and reconstructs the lower values by the minimum rule. It is specific to this grading convention.

## Why the reductions work

For homology, process boundaries from high degree to low. A pivot of an incoming boundary is the leading cell of a cycle. Its outgoing column is therefore a combination of earlier columns and can be skipped. Reduce the other columns while tracking their lifts. The zero columns give monic cycles with leading cells distinct from all incoming boundary pivots. Together the cycles and incoming boundary basis span the kernel, since they have distinct pivots and their number is the nullity. To compute the induced endomorphism, apply the map to these cycles and eliminate against the combined basis, recording only the homology coordinates.

For the connection matrix, work from low degree to high and order each basis by grade. When the leading target and source have equal grade, replace that target by the normalized source boundary and remove the resulting contractible pair. Project other columns by the same relation. The triangular basis changes and contracting homotopy preserve sublevels because both canceled generators have equal grade. The surviving generators in grade \(a\) represent \(H_*(F_a,F_{<a})\). Lower-grade terms are retained as connecting entries. The output is one reduced differential and has no canonical column numbering across different reduction methods.

## Verification and limits

On Linux with GCC 15.2 and Python 3.12, the source archive built successfully and all 109 Python tests and eight CTest targets passed. The five native test executables passed under AddressSanitizer and UndefinedBehaviorSanitizer. A separate C++14 consumer compiled and ran against the installed CMake target. The integration environment used pychomp2 1.1.2 and local builds of DSGRN 1.10.0 and CMGDB 1.5.3+10 with shared SCC traversal enabled.

The [homology tests](../tests/test_coefficients.py) use independent elimination on 200 randomized complexes with chain maps over five prime fields. They verify representative independence modulo boundaries and induced coordinates. The [filtered tests](../tests/test_filtered.py) compare all interval quotients and inclusion ranks on 120 randomized filtrations. Native tests also check signed incidences, twisted grading, invalid inputs, extreme coefficients and long sparse columns. The [integration instructions](../README.md#both-consumers) include the exhaustive field sweep.

The graph and algebra interfaces remain separate from the installed DSGRN and CMGDB packages. Changing a prime in CHomP-B recomputes this algebra from the signed chains. It does not change either application's graph pruning, published labels or shift-class implementation. The new kernels prioritize exactness and reproducible comparisons. Sparse elimination can create dense intermediate columns. For large complexes the next performance comparison should measure fill and peak storage against specialized matching methods before changing a production default.
