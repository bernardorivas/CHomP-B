# Integral homology and the DSGRN torsion search

CHomP-B 0.3.0, December 29, 2026

**Every interval of the ordinary one- and two-dimensional rook filtration has torsion-free integral homology.** In three dimensions only \(H_1\) can contain torsion. A cubical example realizes \(\mathbb Z/2\) using the same top-cell minimum grading rule. Its labels were chosen by hand. In the DSGRN networks and wall assignments tested here, no interval had torsion.

## What the search establishes

The calculation starts with the signed cellular chains over \(\mathbb Z\). Every nonunit Smith factor appears in the result, including factors divisible only by primes that were absent from the earlier [field comparison](coefficients.md). For the intervals in this search the resulting Betti numbers therefore agree over **all fields**. Induced maps and individual connecting coefficients can still depend on the characteristic or choice of basis.

| Level 3 inputs | Graphs | Grade instances | Grades after unit cancellation | Reduced intervals checked | Intervals with torsion |
|---|---:|---:|---:|---:|---:|
| Parameters in 32 networks | 2,170 | 982,289 | 2,389 | 2,923 | 0 |
| Exhaustive small wall assignments | 39,294 | 1,170,526 | 130,617 | 367,408 | 0 |
| Sampled larger wall assignments | 1,500 | 302,344 | 3,950 | 10,405 | 0 |
| Total | 42,964 | 2,455,159 | 136,956 | 380,736 | 0 |

The counts are per input. Different parameters and searches may give the same graph. A grade is an integer label on a cell of the ordinary complex after fringe removal. A reduced interval has both endpoints among the grades of remaining cells after filtered cancellation. Every original interval either reduces to zero or gives the same reduced subquotient as one of these intervals. This is why the number of queries can be smaller than the number of original grades.

- The [network search](../tools/check_network_torsion.py) used all parameters of every signed three- and four-node ring, two three-dimensional branching networks and two four-dimensional product systems. It sampled 16 parameter IDs from each of four additional branching systems with seed 1729. Terminal coordinates used zero thresholds. The 10 three-dimensional networks gave 648 parameters and 95,176 grades. The 22 four-dimensional networks gave 1,522 parameters and 887,113 grades.
- The network search also computed each grade directly, before any unit cancellation. DSGRN retained 2,468 grade instances in its Morse graphs, including 79 with zero index. The other 979,821 grades were included in the calculation. All integral predictions matched the connection-matrix ranks over \(\mathbb F_2,\mathbb F_3,\mathbb F_5\). The characteristic-two results matched PyCHomP's counts and the labels at every retained node.
- The [interval search](../tools/check_rook_torsion.py) used the same networks and the [earlier exhaustive grids](../tools/check_rook_fields.py). It also sampled 500 assignments each on threshold counts (1,1,1), (2,2,2) and (1,1,1,1), with replacement, using seed 20261229. Each exterior face points inward. Both one-sided signs at each interior wall were allowed independently. A combinatorial wall assignment need not be realizable by a regulatory network.
- For each reduced interval, the search checked the universal coefficient prediction against separate reductions of the original filtration over the three primes. These comparisons use ranks of interval quotients. They do not require the reductions to choose the same cycle representatives.

## Why small dimensions are special

Write \(K\) for the ordinary rectangular cubical complex after removing cells with right-fringe extent. DSGRN uses the flattened wrap to assign grades on the padded grid before this restriction. The following proof concerns the resulting ordinary complex. In particular, it uses the absence of identified opposite faces. For integers \(a\le b\), put \(X=F_b\), \(A=F_{<a}\) for the sublevels of the cell grades. The relative boundary matrices are submatrices of those of \(K\).

In every dimension each column of \(\partial_1\) has at most two unit entries, of opposite sign when both are present. In ambient dimension \(D\), each row of \(\partial_D\) has the same property. Indeed, at most two full cubes meet a codimension-one face, with opposite induced orientations. Deleting the cells of \(A\) and those outside \(X\) preserves these properties.

Every square minor of either matrix has determinant \(0\) or \(\pm1\). For the column condition, expand along a column with at most one nonzero entry and use induction. If no such column exists, every column sums to zero. The row case follows by transposing. Thus both matrices are totally unimodular. Their nonzero Smith factors are all one. The analogous relation between boundary minors and relative torsion in simplicial complexes is studied by [Dey, Hirani and Krishnamoorthy](https://arxiv.org/abs/1001.0338).

In dimensions one and two these are all possible nonzero differentials. The top homology is a subgroup of a free abelian group, so every relative group is free. In dimension three only \(\partial_2\) remains, and only \(H_1(X,A)\) can have torsion.

There is a sharper three-dimensional criterion. Every subcomplex \(L\subset K\) has free \(H_1(L)\), since \(K\) is contractible and \(H_1(L)\cong H_2(K,L)\). The exact sequence of \((X,A)\) gives

\[
0 \longrightarrow \operatorname{coker}\big(H_1(A)\to H_1(X)\big)
\longrightarrow H_1(X,A)
\longrightarrow \ker\big(H_0(A)\to H_0(X)\big)
\longrightarrow 0 .
\]

The right-hand group is free. Torsion occurs precisely when the image of \(H_1(A)\) is not saturated in \(H_1(X)\), meaning that some class outside the image has a nonzero multiple inside it. In particular, intervals beginning at the first grade or ending at the last grade are torsion-free. All homology in this argument has integer coefficients.

## A positive control in the same grading convention

The [winding example](../examples/winding.py) first constructs a square solid torus and an edge loop winding twice around its hole. It then doubles the scale of that loop and places a unit cube at every lattice point along the scaled path. This produces a tube \(A\) of 88 cubes inside a solid torus \(X\) of 480 cubes. The [geometry test](../tests/test_rook_winding.py) checks the single cycle of face adjacencies, the absence of nonlocal contacts and the winding number.

Cut the tube at a cube on a straight segment. The remaining chain is contractible by adjoining successive cubes along a face. At a bend the extra intersection lies in that face. Reattaching the removed cube along two disjoint opposite faces gives \(H_1(A)=\mathbb Z\), generated by the center loop. Its inclusion into \(X\) has degree two. Hence \(H_1(X,A)=\mathbb Z/2\), and all other relative groups vanish.

On the padded grid with widths (14,14,4), assign grade 0 to the tube, 1 to the rest of the solid torus, 2 to the central hole and 3 to the right fringe. Minimum extension and fringe removal give the grade-one quotient with cell counts (416, 1280, 1256, 392). Direct relative homology, the grade calculation and the filtered interval query all recover the single invariant factor 2 in degree one.

Thus ordinary cubical geometry and minimum extension alone cannot rule out torsion in three dimensions. **The remaining question is whether the allowed rook transitions force the inclusion image to be saturated.** A targeted search could test candidate nested solid tori for realizable strongly connected components and their ordering under the wall-sign rules. The hand-assigned grading provides no such realization.

## Implementation

The [integer kernel](../include/chomp_b/Integral.h) accepts the existing sparse signed 64-bit input triples. It accumulates duplicates, checks \(\partial^2=0\) and performs the elimination using arbitrary-precision Boost.Multiprecision integers. Index bounds are checked before dropping zeros. In a graded input, every surviving term must weakly decrease grade.

The sparse matrix keeps a column for each nonzero column index and a set of incident columns for each nonzero row. Integer column operations isolate a pivot row. A nonzero remainder becomes a strictly smaller pivot. Once the row is isolated, a row operation can change a single entry of the pivot column without changing any other column. When the pivot divides the rest of its column, the column can be cleared. Replacing pairs of diagonal values by their gcd and lcm puts the diagonal in divisibility order. Equal factors are stored in runs during this step.

For \(n_d=\operatorname{rank} C_d\) and \(r_d=\operatorname{rank}\partial_d\), the free rank of \(H_d\) is \(n_d-r_d-r_{d+1}\). Its torsion factors are precisely the Smith factors greater than one of \(\partial_{d+1}\). Indeed, the quotient \(C_d/\operatorname{im}\partial_{d+1}\) maps onto the free group \(\operatorname{im}\partial_d\) with kernel \(H_d\). This is the [Smith form calculation of homology](https://www.matem.unam.mx/~omar/mathX27/smith-form.html). The field prediction adds one to the ranks in degrees \(d\) and \(d+1\) for every invariant factor of \(H_d\) divisible by the chosen prime, by the [universal coefficient theorem](https://pi.math.cornell.edu/~hatcher/AT/ATch3.4.pdf#page=4).

The [integral filtration](../include/chomp_b/IntegralFiltration.h) cancels a source and target only if they have the same grade and the pivot is \(+1\) or \(-1\). The change of basis and contraction preserve sublevels. Each canceled pair in an interval contributes a unit factor, which the query restores in reporting the original boundary ranks and Smith factors. The residual complex can still have internal differentials or cancelable pairs. The exact interval calculation handles these by Smith reduction. No claim of a minimal or canonical integral connection matrix is needed.

The output describes abelian groups. It does not yet supply integral representative cycles, Smith change-of-basis matrices or induced maps on torsion. Sparse elimination can create fill and large coefficients. Integer inputs remain limited to signed 64-bit entries, even though intermediate and output coefficients can exceed that range. Use the filtered model's interval method to keep its residual data in arbitrary precision.

## Verification

The [build guide](../README.md#both-consumers) lists the reproduction commands. The independent [Smith tests](../tests/test_integral.py) check determinantal divisors on 200 randomized matrices and their transposes, randomized chain complexes, exact cancellation and an invariant factor with 18,901 bits. The [filtration tests](../tests/test_integral_filtered.py) compare direct and reduced computations on all intervals of 100 randomized integer filtrations, including gaps in the grading. Additional comparisons against SymPy covered rectangular matrices and diagonals with repeated factors. The package tests themselves do not depend on SymPy.

The source distribution passed 171 Python tests and all nine CTest targets, including the consumer comparisons. All six native suites passed with AddressSanitizer and UndefinedBehaviorSanitizer. A separate C++14 client used the installed CMake package to compute integral homology and query an interval. With `CHOMP_B_INTEGRAL=OFF`, 113 Python tests passed and 58 were skipped.
