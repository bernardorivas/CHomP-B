"""Independent checks for finite-field homology and induced maps."""

from random import Random

import pytest

import chomp_b as flow


PRIMES = (2, 3, 5, 101, 2147483647)
MIN_INT64 = -(1 << 63)
MAX_INT64 = (1 << 63) - 1


def columns(entries, rows, cols, prime):
    result = [[0] * rows for _ in range(cols)]
    for row, col, value in entries:
        result[col][row] = (result[col][row] + value) % prime
    return result


def rank(vectors, prime):
    """Compute the dimension of a span by eliminating leading coordinates."""
    pivots = {}
    for vector in vectors:
        x = vector[:]
        for i in range(len(x)):
            value = x[i]
            if not value:
                continue
            if i not in pivots:
                inverse = pow(value, -1, prime)
                pivots[i] = [(a * inverse) % prime for a in x]
                break
            x = [(a - value * b) % prime for a, b in zip(x, pivots[i])]
    return len(pivots)


def apply(matrix, vector, rows, prime):
    return [sum(c[i] * x for c, x in zip(matrix, vector)) % prime for i in range(rows)]


def check_result(counts, boundary, prime, chain_map=None):
    result = flow.homology(counts, boundary, prime, chain_map=chain_map)
    groups = [columns(entries, counts[d-1] if d else 0, n, prime)
              for d, (entries, n) in enumerate(zip(boundary, counts))]
    ranks = [rank(group, prime) for group in groups]
    betti = [n - r - s for n, r, s in zip(counts, ranks, ranks[1:] + [0])]
    assert result.boundary_ranks == ranks
    assert result.betti == betti
    assert flow.betti_numbers(counts, boundary, prime) == betti
    assert len(result.cycles) == len(counts)
    if chain_map is None:
        assert result.induced_maps == []
    else:
        assert len(result.induced_maps) == len(counts)

    for d, n in enumerate(counts):
        basis = []
        for sparse in result.cycles[d]:
            x = [0] * n
            for i, value in sparse:
                assert 0 <= i < n and 0 < value < prime
                assert x[i] == 0
                x[i] = value
            assert not any(apply(groups[d], x, counts[d-1] if d else 0, prime))
            basis.append(x)
        image = groups[d+1] if d+1 < len(counts) else []
        assert len(basis) == betti[d]
        assert rank(image + basis, prime) == rank(image, prime) + betti[d]

        if chain_map is None:
            continue
        induced = result.induced_maps[d]
        assert len(induced) == betti[d]
        assert all(len(row) == betti[d] for row in induced)
        assert all(0 <= value < prime for row in induced for value in row)
        action = columns(chain_map[d], n, n, prime)
        for j, cycle in enumerate(basis):
            mapped = apply(action, cycle, n, prime)
            representative = apply(basis, [row[j] for row in induced], n, prime)
            difference = [(a - b) % prime for a, b in zip(mapped, representative)]
            assert rank(image + [difference], prime) == rank(image, prime)
    return result


@pytest.mark.parametrize("prime", PRIMES)
def test_torsion_and_degree_zero(prime):
    # The cellular chain complex of the real projective plane.
    boundary = [[], [], [(0, 0, 2)]]
    result = check_result([1, 1, 1], boundary, prime)
    assert result.betti == ([1, 1, 1] if prime == 2 else [1, 0, 0])
    assert result.boundary_ranks == [0, 0, int(prime != 2)]
    endomorphism = [[(0, 0, -1)], [(0, 0, 3)], [(0, 0, 3)]]
    mapped = check_result([1, 1, 1], boundary, prime, endomorphism)
    assert mapped.induced_maps == [[[prime-1]], *([[[1]], [[1]]] if prime == 2 else [[], []])]


@pytest.mark.parametrize("counts", [[], [0], [0, 2, 0, 1, 0], [3, 0, 0, 3]])
def test_empty_groups_and_identity(counts):
    boundary = [[] for _ in counts]
    identity = [[(i, i, 1) for i in range(n)] for n in counts]
    check_result(counts, boundary, 5)
    result = check_result(counts, boundary, 5, identity)
    assert result.induced_maps == [
        [[int(i == j) for j in range(n)] for i in range(n)] for n in counts
    ]


@pytest.mark.parametrize("prime", PRIMES)
def test_signed_duplicates_and_cancellation(prime):
    # The sum of the first two terms is -1. The third term cancels it.
    terms = [(0, 0, MIN_INT64), (0, 0, MAX_INT64), (0, 0, 1)]
    boundary = [[], terms + [(1, 0, -prime), (0, 1, prime)]]
    action = [terms + [(1, 0, -1), (0, 1, MAX_INT64)] * 3, terms * 2]
    result = check_result([2, 2], boundary, prime, action)
    assert result.betti == [2, 2]
    assert result.induced_maps[1] == [[0, 0], [0, 0]]


def triplets(matrix, prime, random):
    """Split entries into signed summands and shuffle duplicate coordinates."""
    entries = []
    for i, row in enumerate(matrix):
        for j, value in enumerate(row):
            if value == 0 and random.randrange(5):
                continue
            a = random.choice([MIN_INT64, MAX_INT64, random.randrange(-100, 101)])
            b = (value - a) % prime
            entries.extend([(i, j, a), (i, j, b)])
    random.shuffle(entries)
    return entries


def random_complex(prime, random):
    # In degree d the basis consists of boundaries, homology representatives,
    # then lifts of boundaries in degree d-1. The differential maps lifts to
    # their corresponding boundaries by the identity.
    length = random.randrange(1, 7)
    ranks = [0] + [random.randrange(4) for _ in range(length - 1)] + [0]
    betti = [random.randrange(4) for _ in range(length)]
    counts = [ranks[d] + betti[d] + ranks[d+1] for d in range(length)]
    boundary = [[[0] * n for _ in range(counts[d-1] if d else 0)]
                for d, n in enumerate(counts)]
    action = [[[0] * n for _ in range(n)] for n in counts]
    for d, n in enumerate(counts):
        b, h = ranks[d+1], betti[d]
        for i in range(ranks[d]):
            boundary[d][i][b+h+i] = 1
        # An arbitrary action on cycles, with the boundary block copied to
        # the corresponding lifts one degree higher.
        for i in range(b+h):
            for j in range(b, b+h):
                action[d][i][j] = random.randrange(prime)
        for i in range(b):
            for j in range(b):
                value = random.randrange(prime)
                action[d][i][j] = value
                offset = counts[d+1] - b
                action[d+1][offset+i][offset+j] = value
        for i in range(b+h):
            for j in range(b+h, n):
                action[d][i][j] = random.randrange(prime)

    # Conjugate by elementary shears independently in every degree. All
    # resulting matrices still form a chain complex and a chain map.
    for d, n in enumerate(counts):
        if n < 2:
            continue
        for _ in range(3*n):
            i, j = random.sample(range(n), 2)
            a = random.randrange(prime)
            for matrix in (boundary[d], action[d]):
                for row in matrix:
                    row[i] = (row[i] + a * row[j]) % prime
            for matrix in (action[d], boundary[d+1] if d+1 < length else None):
                if matrix is not None:
                    matrix[j] = [(x - a*y) % prime for x, y in zip(matrix[j], matrix[i])]

    return (counts, [triplets(m, prime, random) for m in boundary],
            [triplets(m, prime, random) for m in action], betti)


@pytest.mark.parametrize("prime", PRIMES)
def test_random_complexes_and_maps(prime):
    random = Random(742)
    for _ in range(40):
        counts, boundary, action, expected = random_complex(prime, random)
        result = check_result(counts, boundary, prime, action)
        assert result.betti == expected
        assert check_result(counts, boundary, prime).betti == expected


def test_validation_over_the_selected_field():
    boundary = [[], [(0, 0, 2)], [(0, 0, 3)]]
    assert check_result([1, 1, 1], boundary, 2).betti == [1, 0, 0]
    assert check_result([1, 1, 1], boundary, 3).betti == [0, 0, 1]
    with pytest.raises(ValueError):
        flow.homology([1, 1, 1], boundary, 5)
    # Even an acyclic complex requires a commuting chain map.
    interval = [[], [(0, 0, 1)]]
    action = [[(0, 0, 6)], [(0, 0, 1)]]
    assert check_result([1, 1], interval, 5, action).betti == [0, 0]
    with pytest.raises(ValueError):
        flow.homology([1, 1], interval, 3, chain_map=action)


@pytest.mark.parametrize("prime", [0, 1, 4, 9, 561, 2147483646, 2147483648])
def test_invalid_field(prime):
    with pytest.raises((ValueError, OverflowError)):
        flow.homology([1], [[]], prime)


@pytest.mark.parametrize("counts,boundary,action", [
    ([1], [], None),
    ([], [[]], None),
    ([1], [[(0, 0, 1)]], None),
    ([1, 1], [[], [(1, 0, 0)]], None),
    ([1, 1], [[], [(0, 1, 5)]], None),
    ([1, 1], [[], []], [[]]),
    ([1], [[]], [[(1, 0, 1)]]),
    ([1], [[]], [[(0, 1, 1)]]),
])
def test_malformed_shapes_and_indices(counts, boundary, action):
    with pytest.raises((ValueError, IndexError)):
        flow.homology(counts, boundary, 5, chain_map=action)
