"""Check connection matrices through subquotients and persistent ranks."""

from itertools import combinations_with_replacement
from random import Random

import pytest

import chomp_b as flow
from test_coefficients import MAX_INT64, MIN_INT64, apply, columns, rank, triplets


def interval_data(grades, boundary, prime, lower, upper):
    """Dimensions and ranks on the quotient F_upper / F_{<lower}."""
    selected = [[i for i, g in enumerate(row) if lower <= g <= upper] for row in grades]
    counts = [len(row) for row in selected]
    ranks = [0] * len(counts)
    for d in range(1, len(grades)):
        rows = {i: j for j, i in enumerate(selected[d-1])}
        cols = {i: j for j, i in enumerate(selected[d])}
        entries = [(rows[i], cols[j], a) for i, j, a in boundary[d] if i in rows and j in cols]
        ranks[d] = rank(columns(entries, counts[d-1], counts[d], prime), prime)
    betti = [n - r - s for n, r, s in zip(counts, ranks, ranks[1:] + [0])]
    return counts, ranks, betti


def persistence_ranks(grades, boundary, prime, levels):
    """Compute ranks of all maps H(F_a) -> H(F_b) without choosing homology bases."""
    data = {(a, b): interval_data(grades, boundary, prime, a, b)
            for a, b in combinations_with_replacement(levels, 2)}
    result = {}
    for i, a in enumerate(levels):
        counts, ranks, _ = data[levels[0], a]
        for b in levels[i:]:
            # The cycles in F_a are quotiented by the intersection of the
            # boundaries in F_b with F_a. Projection onto F_b/F_a measures
            # the codimension of that intersection in the boundary space.
            full = data[levels[0], b][1]
            quotient = data[levels[i+1], b][1] if b != a else [0] * len(counts)
            result[a, b] = [n - r - s + t for n, r, s, t in
                            zip(counts, ranks, full[1:] + [0], quotient[1:] + [0])]
    return {key: value[2] for key, value in data.items()}, result


def check_connection(grades, boundary, prime):
    result = flow.connection_matrix(grades, boundary, prime)
    levels = sorted({g for row in grades for g in row})
    assert len(result.grades) == len(result.boundary) == len(grades)
    assert result.counts == list(map(len, result.grades))
    assert {g for row in result.grades for g in row} <= set(levels)
    matrices = []
    for d, entries in enumerate(result.boundary):
        if d == 0:
            assert entries == []
        seen = set()
        for i, j, a in entries:
            assert 0 <= i < result.counts[d-1] and 0 <= j < result.counts[d]
            assert 0 < a < prime and (i, j) not in seen
            assert result.grades[d-1][i] < result.grades[d][j]
            seen.add((i, j))
        matrices.append(columns(entries, result.counts[d-1] if d else 0,
                                result.counts[d], prime))
        if d >= 2:
            for col in matrices[d]:
                assert not any(apply(matrices[d-1], col, result.counts[d-2], prime))

    original = persistence_ranks(grades, boundary, prime, levels)
    reduced = persistence_ranks(result.grades, result.boundary, prime, levels)
    assert reduced == original
    local = {g: original[0][g, g] for g in levels}
    assert result.betti_by_grade == local
    for g in levels:
        assert [row.count(g) for row in result.grades] == local[g]
    return result


@pytest.mark.parametrize("prime", [2, 3, 5, 2147483647])
def test_intermediate_gradient_creates_connection(prime):
    # The middle edge identifies the middle vertex with the lower one.
    # The upper edge then has a nonzero boundary in the lower grade.
    grades = [[-5, 3], [3, 17]]
    boundary = [[], [(0, 0, -1), (1, 0, 1), (1, 1, 1)]]
    result = check_connection(grades, boundary, prime)
    assert result.betti_by_grade == {-5: [1, 0], 3: [0, 0], 17: [0, 1]}
    assert len(result.boundary[1]) == 1


@pytest.mark.parametrize("prime", [2, 3, 5, 2147483647])
def test_two_paths_can_cancel(prime):
    # Eliminating both middle pairs produces a coefficient of magnitude 5
    # in the original endpoint bases. Only its vanishing is basis-independent.
    grades = [[0, 1, 1], [1, 1, 2]]
    boundary = [[], [(0, 0, 1), (1, 0, 1), (0, 1, 4), (2, 1, 1),
                     (1, 2, 1), (2, 2, 1)]]
    result = check_connection(grades, boundary, prime)
    assert result.counts == [1, 1]
    assert bool(result.boundary[1]) == (prime != 5)


@pytest.mark.parametrize("prime", [2, 3, 5])
def test_local_torsion_and_connecting_map(prime):
    grades = [[0, 1], [1, 2]]
    boundary = [[], [(0, 0, 1), (1, 0, 2), (1, 1, 1)]]
    result = check_connection(grades, boundary, prime)
    assert result.betti_by_grade[1] == ([1, 1] if prime == 2 else [0, 0])
    assert len(result.boundary[1]) == (2 if prime == 2 else 1)


def test_filled_triangle_with_unsorted_grades():
    # Vertices a,b,c and oriented edges ab,bc,ca. The two middle edges
    # share c and the last face kills the cycle they form with ab.
    grades = [[0, 0, 1], [2, 1, 1], [3]]
    boundary = [[], [(0, 0, -1), (1, 0, 1), (1, 1, -1), (2, 1, 1),
                     (2, 2, -1), (0, 2, 1)], [(0, 0, 1), (1, 0, 1), (2, 0, 1)]]
    result = check_connection(grades, boundary, 5)
    assert result.counts == [2, 2, 1]
    assert result.betti_by_grade[1] == [0, 1, 0]


@pytest.mark.parametrize("grades", [[], [[]], [[], [0, 2], [], [1], []]])
def test_empty_degrees(grades):
    result = check_connection(grades, [[] for _ in grades], 3)
    assert result.counts == list(map(len, grades))


def test_extreme_labels_and_duplicate_coefficients():
    grades = [[MIN_INT64, MAX_INT64], [MAX_INT64, 0]]
    # The forbidden upward entry cancels modulo 5, and the upper edge
    # has a unit coefficient at its endpoint in the same grade.
    boundary = [[], [(1, 1, MAX_INT64), (1, 1, MIN_INT64), (1, 1, 1),
                     (0, 1, -1), (1, 0, MAX_INT64), (1, 0, MAX_INT64)]]
    result = check_connection(grades, boundary, 5)
    assert result.betti_by_grade[MAX_INT64] == [0, 0]
    assert result.counts == [1, 1]


def random_filtered_complex(random, prime):
    # Start with independent generators and two-term summands. A lower
    # generator can be killed at its own grade or a later one.
    grades = [[] for _ in range(random.randrange(2, 6))]
    pairs = [[] for _ in grades]
    for d, row in enumerate(grades):
        row.extend(random.randrange(5) for _ in range(random.randrange(4)))
        if d:
            for _ in range(random.randrange(4)):
                lower = random.randrange(5)
                pairs[d].append((len(grades[d-1]), len(row), random.randrange(1, prime)))
                grades[d-1].append(lower)
                row.append(random.randrange(lower, 5))
    matrices = [[[0] * len(row) for _ in range(len(grades[d-1]) if d else 0)]
                for d, row in enumerate(grades)]
    for d, entries in enumerate(pairs):
        for i, j, value in entries:
            matrices[d][i][j] = value

    # Apply inverse row and column operations to adjacent differentials.
    # A column may absorb a generator born no later than itself.
    for d, row in enumerate(grades):
        if len(row) < 2:
            continue
        for _ in range(3 * len(row)):
            i, j = random.sample(range(len(row)), 2)
            if row[i] < row[j]:
                i, j = j, i
            a = random.randrange(prime)
            for target in matrices[d]:
                target[i] = (target[i] + a * target[j]) % prime
            if d+1 < len(grades):
                matrix = matrices[d+1]
                matrix[j] = [(x - a*y) % prime for x, y in zip(matrix[j], matrix[i])]
    return grades, [triplets(m, prime, random) for m in matrices]


@pytest.mark.parametrize("prime", [2, 3, 5, 2147483647])
def test_random_filtrations(prime):
    random = Random(193)
    for _ in range(30):
        grades, boundary = random_filtered_complex(random, prime)
        check_connection(grades, boundary, prime)


@pytest.mark.parametrize("grades,boundary", [
    ([[0]], []),
    ([[0]], [[(0, 0, 1)]]),
    ([[0], [0]], [[], [(1, 0, 1)]]),
    ([[0], [0]], [[], [(0, 1, 1)]]),
    ([[2], [1]], [[], [(0, 0, 1)]]),
    ([[0], [1], [2]], [[], [(0, 0, 1)], [(0, 0, 1)]]),
])
def test_invalid_filtered_input(grades, boundary):
    with pytest.raises((ValueError, IndexError)):
        flow.connection_matrix(grades, boundary, 5)


def test_invalid_field():
    with pytest.raises(ValueError):
        flow.connection_matrix([[0]], [[]], 9)
