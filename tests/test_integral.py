"""Independent integer homology checks using determinantal divisors."""

from itertools import combinations
from math import gcd
from random import Random

import pytest

import chomp_b as flow

pytestmark = pytest.mark.skipif(not hasattr(flow, "integral_homology"), reason="Integer module disabled")


MAX = (1 << 63) - 1
MIN = -(1 << 63)


def determinant(matrix):
    if not matrix:
        return 1
    return sum(
        (-1)**j * a * determinant([row[:j] + row[j+1:] for row in matrix[1:]])
        for j, a in enumerate(matrix[0]) if a
    )


def factors_from_minors(rows, cols, entries):
    """The gcd of all k-minors is the product of the first k factors."""
    matrix = [[0] * cols for _ in range(rows)]
    for i, j, a in entries:
        matrix[i][j] += a
    factors = []
    previous = 1
    for k in range(1, min(rows, cols) + 1):
        divisor = 0
        for indices in combinations(range(rows), k):
            for columns in combinations(range(cols), k):
                minor = [[matrix[i][j] for j in columns] for i in indices]
                divisor = gcd(divisor, determinant(minor))
        if divisor == 0:
            break
        assert divisor % previous == 0
        factors.append(divisor // previous)
        previous = divisor
    return factors


def check_homology(counts, boundary):
    result = flow.integral_homology(counts, boundary)
    factors = [factors_from_minors(counts[d-1] if d else 0, n, boundary[d])
               for d, n in enumerate(counts)]
    ranks = list(map(len, factors))
    assert result.smith_factors == factors
    assert result.boundary_ranks == ranks
    assert result.betti == [n - r - s for n, r, s in zip(counts, ranks, ranks[1:] + [0])]
    assert result.torsion == [[a for a in incoming if a > 1]
                              for incoming in (factors[1:] + [[]])[:len(counts)]]
    for p in (2, 3, 5, 101, 2147483647):
        assert result.betti_mod(p) == flow.betti_numbers(counts, boundary, p)
    return result


@pytest.mark.parametrize("rows,cols,entries,expected", [
    (0, 0, [], []),
    (0, 7, [], []),
    (4, 0, [], []),
    (3, 2, [], []),
    (2, 3, [(0, 1, 6), (1, 2, -15)], [3, 30]),
    (3, 3, [(0, 0, -12), (1, 1, 20), (2, 2, 18)], [2, 12, 180]),
    (2, 2, [(0, 0, 6), (0, 1, -9), (1, 0, -4), (1, 1, 6)], [1]),
    (1, 1, [(0, 0, MIN)], [1 << 63]),
    (1, 1, [(0, 0, MAX)] * 3, [3 * MAX]),
    (1, 1, [(0, 0, MIN), (0, 0, MAX), (0, 0, 1)], []),
    (2, 2, [(0, 0, MAX), (0, 1, 1), (1, 1, MIN)], [1, -MIN * MAX]),
    (3, 3, [(0, 0, MAX), (1, 1, MAX), (2, 2, MAX), (0, 1, 1), (1, 2, 1)],
     [1, 1, MAX**3]),
])
def test_smith_factors(rows, cols, entries, expected):
    assert factors_from_minors(rows, cols, entries) == expected
    assert flow.smith_factors(rows, cols, entries) == expected


def test_large_intermediates_with_small_final_factors():
    # Two almost parallel columns have determinant one, even though
    # their cross-products exceed the range of a signed 64-bit integer.
    entries = [(0, 0, MAX), (1, 0, MAX - 1), (0, 1, MAX - 1), (1, 1, MAX - 2)]
    assert flow.smith_factors(2, 2, entries) == [1, 1]
    result = check_homology([2, 2], [[], entries])
    assert result.betti == [0, 0]


def test_skew_and_transpose():
    # A skew-symmetric matrix of odd size has a zero factor. Its
    # nonzero factors are paired, including over the integers.
    entries = [(0, 1, 12), (1, 2, -18), (2, 3, 6), (3, 4, 30), (0, 4, 48)]
    entries += [(j, i, -a) for i, j, a in entries]
    expected = factors_from_minors(5, 5, entries)
    assert expected[0] == expected[1] and expected[2] == expected[3]
    assert flow.smith_factors(5, 5, entries) == expected
    for n in (1, 4096):
        wide = [(0, j, -30 if j % 2 else 18) for j in range(n)]
        expected = [18 if n == 1 else 6]
        assert flow.smith_factors(1, n, wide) == expected
        assert flow.smith_factors(n, 1, [(j, i, a) for i, j, a in wide]) == expected


def test_large_exact_python_integer():
    # The upper bidiagonal has a unit minor of order n-1. Its last
    # invariant factor exceeds Python's default decimal conversion limit.
    n = 300
    entries = [(j, j, MIN) for j in range(n)] + [(j, j+1, 1) for j in range(n-1)]
    factors = flow.smith_factors(n, n, entries)
    assert factors[:-1] == [1] * (n - 1)
    assert factors[-1] == 1 << (63*n)


def test_random_smith_factors():
    random = Random(426)
    for _ in range(200):
        rows, cols = random.randrange(6), random.randrange(6)
        entries = [(i, j, random.randrange(-20, 21))
                   for i in range(rows) for j in range(cols) for _ in range(random.randrange(3))]
        random.shuffle(entries)
        expected = factors_from_minors(rows, cols, entries)
        assert flow.smith_factors(rows, cols, entries) == expected
        assert flow.smith_factors(cols, rows, [(j, i, a) for i, j, a in entries]) == expected


@pytest.mark.parametrize("counts", [[], [0], [0, 2, 0, 1, 0], [3, 0, 0, 3]])
def test_empty_degrees(counts):
    result = check_homology(counts, [[] for _ in counts])
    assert result.betti == counts


def test_torsion_in_adjacent_degrees():
    # The first boundary is (6,-9,0). The second maps onto four
    # times the primitive cycle (3,2,0).
    boundary = [[], [(0, 0, 6), (0, 1, -9)], [(0, 0, 12), (1, 0, 8)]]
    result = check_homology([1, 3, 1], boundary)
    assert result.betti == [0, 1, 0]
    assert result.torsion == [[3], [4], []]
    assert result.betti_mod(2) == [0, 2, 1]
    assert result.betti_mod(3) == [1, 2, 0]


def test_projective_plane():
    result = check_homology([1, 1, 1], [[], [], [(0, 0, 2)]])
    assert result.betti == [1, 0, 0]
    assert result.torsion == [[], [2], []]
    assert result.betti_mod(2) == [1, 1, 1]


def test_large_torsion_and_exact_cancellation():
    entries = [(0, 0, MAX), (0, 1, 1), (1, 1, MIN)]
    result = check_homology([2, 2], [[], entries])
    assert result.torsion == [[-MIN * MAX], []]
    boundary = [[], [(0, 0, MIN), (0, 1, MAX)], [(0, 0, MAX), (1, 0, MIN),
                                                  (1, 0, MAX), (1, 0, MAX), (1, 0, 2)]]
    # The second column entry sums to 2**63, so the products cancel.
    result = check_homology([1, 2, 1], boundary)
    assert result.betti == [0, 0, 0]
    assert result.torsion == [[], [], []]


def test_random_integer_complexes():
    random = Random(126)
    for _ in range(80):
        length = random.randrange(1, 6)
        ranks = [0] + [random.randrange(3) for _ in range(length - 1)] + [0]
        free = [random.randrange(2) for _ in range(length)]
        counts = [free[d] + ranks[d] + ranks[d+1] for d in range(length)]
        matrices = [[[0] * n for _ in range(counts[d-1] if d else 0)]
                    for d, n in enumerate(counts)]
        for d, n in enumerate(counts):
            for j in range(ranks[d]):
                matrices[d][j][n - ranks[d] + j] = random.choice([-12, -6, -1, 2, 5, 14])
        # Inverse shears in adjacent boundary matrices preserve the chain
        # condition and all Smith factors while introducing mixed entries.
        for d, n in enumerate(counts):
            if n < 2:
                continue
            for _ in range(3 * n):
                i, j = random.sample(range(n), 2)
                a = random.randrange(-3, 4)
                for row in matrices[d]:
                    row[i] += a * row[j]
                if d+1 < length:
                    matrix = matrices[d+1]
                    matrix[j] = [x - a*y for x, y in zip(matrix[j], matrix[i])]
        boundary = []
        for matrix in matrices:
            entries = [(i, j, a) for i, row in enumerate(matrix) for j, a in enumerate(row) if a]
            random.shuffle(entries)
            boundary.append(entries)
        assert check_homology(counts, boundary).betti == free


@pytest.mark.parametrize("first,second", [(6, 5), (1 << 32, 1 << 32), (MIN, MIN)])
def test_integral_boundary_square_must_vanish(first, second):
    boundary = [[], [(0, 0, first)], [(0, 0, second)]]
    with pytest.raises(ValueError):
        flow.integral_homology([1, 1, 1], boundary)


@pytest.mark.parametrize("counts,boundary", [
    ([], [[]]), ([1], []), ([1], [[(0, 0, 0)]]),
    ([1, 1], [[], [(1, 0, 0)]]), ([1, 1], [[], [(0, 1, 3)]]),
])
def test_invalid_chain_shape(counts, boundary):
    with pytest.raises((ValueError, IndexError)):
        flow.integral_homology(counts, boundary)


@pytest.mark.parametrize("entries", [[(0, 1, 0)], [(1, 0, 0)], [(0, 1, 1)], [(1, 0, 1)]])
def test_invalid_matrix_indices(entries):
    with pytest.raises((ValueError, IndexError)):
        flow.smith_factors(1, 1, entries)


@pytest.mark.parametrize("prime", [0, 1, 4, 9, 561, 2147483646, 2147483648])
def test_invalid_prime(prime):
    result = flow.integral_homology([1], [[]])
    with pytest.raises((ValueError, OverflowError)):
        result.betti_mod(prime)
