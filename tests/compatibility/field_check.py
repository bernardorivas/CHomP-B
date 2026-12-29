#!/usr/bin/env python3
"""Compare Betti numbers of a six-vertex projective plane over F2 and F5.

Run with Python containing pychomp2, chomp_b and CMGDB.
"""

from collections import Counter, defaultdict
from itertools import combinations

import CMGDB
import chomp_b
import pychomp


def triangulation():
    # Cone off a pentagon with vertex 5. Add a second triangle on each
    # pentagon edge using the opposite vertex. All diagonals occur twice.
    faces = sorted(
        tuple(sorted((i, (i + 1) % 5, third)))
        for i in range(5)
        for third in (5, (i + 3) % 5)
    )
    edges = sorted(combinations(range(6), 2))
    assert Counter(e for f in faces for e in combinations(f, 2)) == {e: 2 for e in edges}
    # Each link is a simple 2-regular graph on five vertices, hence a cycle.
    for v in range(6):
        link = Counter(w for f in faces if v in f for w in f if w != v)
        assert link == {w: 2 for w in range(6) if w != v}
    # The one-skeleton is complete. This connected closed surface has
    # Euler characteristic 1, which identifies it as the projective plane.
    assert 6 - len(edges) + len(faces) == 1
    return [[(v,) for v in range(6)], edges, faces]


def integral_boundaries(cells):
    # Orient every simplex by increasing vertex order.
    boundaries = [[]]
    for degree in (1, 2):
        row = {face: i for i, face in enumerate(cells[degree - 1])}
        entries = []
        for col, simplex in enumerate(cells[degree]):
            for k in range(degree + 1):
                face = simplex[:k] + simplex[k + 1:]
                entries.append((row[face], col, (-1) ** k))
        boundaries.append(entries)
    square = defaultdict(int)
    for v, e, a in boundaries[1]:
        for edge, f, b in boundaries[2]:
            if edge == e:
                square[v, f] += a * b
    assert len(square) == 30 and not any(square.values())
    return boundaries


def rank(entries, rows, cols, prime):
    matrix = [[0] * cols for _ in range(rows)]
    for i, j, value in entries:
        matrix[i][j] = value % prime
    pivot = 0
    for col in range(cols):
        row = next((r for r in range(pivot, rows) if matrix[r][col]), None)
        if row is None:
            continue
        matrix[pivot], matrix[row] = matrix[row], matrix[pivot]
        inv = pow(matrix[pivot][col], -1, prime)
        unit = [(x * inv) % prime for x in matrix[pivot]]
        for r in range(pivot + 1, rows):
            factor = matrix[r][col]
            matrix[r] = [(x - factor * y) % prime for x, y in zip(matrix[r], unit)]
        pivot += 1
    return pivot


def main():
    cells = triangulation()
    counts = list(map(len, cells))
    boundaries = integral_boundaries(cells)
    print("Projective plane, cell counts", counts, "and integral boundary squared zero")
    expected = {}
    for p in (2, 5):
        ranks = [rank(boundaries[d], counts[d - 1], counts[d], p) for d in (1, 2)]
        n0, n1, n2 = counts
        r1, r2 = ranks
        expected[p] = [n0 - r1, n1 - r1 - r2, n2 - r2]
        print(f"F{p} ranks", ranks, "Betti numbers", expected[p])
    assert expected == {2: [1, 1, 1], 5: [1, 0, 0]}
    if hasattr(chomp_b, "integral_homology"):
        integral = chomp_b.integral_homology(counts, boundaries)
        assert integral.betti == [1, 0, 0] and integral.torsion == [[], [2], []]
        assert all(integral.betti_mod(p) == expected[p] for p in expected)

    complex_ = pychomp.SimplicialComplex(cells[2])
    assert complex_.count() == counts
    for d in (1, 2):
        for j, simplex in enumerate(cells[d]):
            column = {complex_.idx(cells[d - 1][i]) for i, k, a in boundaries[d]
                      if k == j and a % 2}
            assert complex_.boundary({complex_.idx(simplex)}) == column
    matrix = pychomp.ConnectionMatrix(pychomp.GradedComplex(complex_, lambda _: 0))
    assert matrix.count()[0] == expected[2]
    assert all(not matrix.complex().boundary({i}) for i in matrix.complex())
    print("PyCHomP graded reduction", matrix.count()[0])

    identity = [[(i, i, 1) for i in range(n)] for n in counts]
    for p in (2, 5):
        native = chomp_b.homology(counts, boundaries, p, identity)
        assert native.betti == expected[p]
        assert native.induced_maps == [
            [[int(i == j) for j in range(n)] for i in range(n)] for n in expected[p]
        ]
    result = CMGDB.ComputeRelativeShiftClass(counts, boundaries, identity)
    assert result["coefficient_field"] == 5
    assert result["homology_dimensions"] == expected[5]
    assert result["induced_maps"] == [[[1]], [], []]
    print("CMGDB explicit chain map", result["homology_dimensions"], result["induced_maps"])


if __name__ == "__main__":
    main()
