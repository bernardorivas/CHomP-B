"""Compare integral filtration intervals with explicit subquotient complexes."""

from itertools import combinations_with_replacement
from random import Random

import pytest

import chomp_b as flow
from test_integral import MAX, MIN, factors_from_minors

pytestmark = pytest.mark.skipif(not hasattr(flow, "integral_homology"), reason="Integer module disabled")


def subquotient(grades, boundary, lower, upper):
    indices = [{j: i for i, j in enumerate(k for k, g in enumerate(group)
                                           if lower <= g <= upper)}
               for group in grades]
    counts = list(map(len, indices))
    entries = [[] for _ in grades]
    for d in range(1, len(grades)):
        rows, cols = indices[d-1], indices[d]
        entries[d] = [(rows[i], cols[j], a) for i, j, a in boundary[d] if i in rows and j in cols]
    return counts, entries


def signature(result):
    return (result.betti, result.boundary_ranks, result.torsion, result.smith_factors)


def check_residual(model, levels):
    grades, boundary = model.grades, model.boundary
    assert model.levels == levels
    assert model.active_grades == sorted({g for group in grades for g in group})
    assert set(model.active_grades) <= set(levels)
    assert len(grades) == len(boundary)
    for d, entries in enumerate(boundary):
        if d == 0:
            assert entries == []
            continue
        seen = set()
        for i, j, a in entries:
            assert 0 <= i < len(grades[d-1]) and 0 <= j < len(grades[d])
            assert grades[d-1][i] <= grades[d][j]
            assert isinstance(a, int) and a != 0 and (i, j) not in seen
            seen.add((i, j))
        if d >= 2:
            for j in range(len(grades[d])):
                for i in range(len(grades[d-2])):
                    assert sum(a * b for r, k, a in boundary[d-1] for s, c, b in entries
                               if r == i and k == s and c == j) == 0


def check_filtration(grades, boundary, extra=()):
    levels = sorted({g for group in grades for g in group})
    model = flow.integral_filtration(grades, boundary)
    check_residual(model, levels)
    assert len(model.grades) == len(grades)
    by_grade = flow.integral_by_grade(grades, boundary)
    assert sorted(by_grade) == levels
    for a, b in combinations_with_replacement(sorted(set(levels).union(extra)), 2):
        counts, entries = subquotient(grades, boundary, a, b)
        raw = flow.integral_homology(counts, entries)
        result = model.interval(a, b)
        assert signature(result) == signature(raw)
        if a == b and a in by_grade:
            assert signature(by_grade[a]) == signature(raw)
        for p in (2, 3, 5):
            assert result.betti_mod(p) == flow.betti_numbers(counts, entries, p)

        # The residual coefficients can exceed int64. Independent minors
        # check them directly with Python integers. A canceled pair adds
        # one unit to its boundary rank in every interval containing it.
        sizes, residual = subquotient(model.grades, model.boundary, a, b)
        units = 0
        for d, size in enumerate(sizes):
            factors = factors_from_minors(sizes[d-1] if d else 0, size, residual[d])
            assert raw.smith_factors[d] == [1] * units + factors
            units = counts[d] - size - units
            assert units >= 0
        assert units == 0
    return model


def test_cancelled_levels_and_absent_bounds():
    grades = [[MIN, -7, 3, MAX], [3, -7, MAX]]
    boundary = [[], [(0, 0, 3), (2, 0, -1), (1, 1, 1), (3, 2, 1)]]
    model = check_filtration(grades, boundary, extra=(-10, -1, 0, 4))
    assert model.levels == [MIN, -7, 3, MAX]
    assert model.active_grades == [MIN]
    assert model.interval(-7, MAX).smith_factors == [[], [1, 1, 1]]
    assert model.interval(-1, 0).betti == [0, 0]
    with pytest.raises(ValueError):
        model.interval(1, -1)


@pytest.mark.parametrize("grades", [[], [[]], [[], [3, 4], [], [1], []]])
def test_empty_groups(grades):
    check_filtration(grades, [[] for _ in grades], extra=(-1, 0, 4, 5))


def test_nonunits_survive_and_change_with_interval():
    # A nonunit at grade 1 and a unit connecting from grade 2. The
    # interval [1,2] has a primitive image even though [1,1] has torsion.
    grades = [[0, 1], [1, 2]]
    boundary = [[], [(0, 0, 3), (1, 0, 2), (1, 1, 1)]]
    model = check_filtration(grades, boundary)
    assert model.interval(1, 1).torsion == [[2], []]
    assert model.interval(1, 2).smith_factors == [[], [1]]
    assert model.interval(0, 2).torsion == [[3], []]


def test_local_bezout_and_unit_restoration():
    # Neither entry in the middle column is a unit, but their gcd is one.
    grades = [[0, 1, 1], [1, 2, 3]]
    boundary = [[], [(0, 0, -5), (1, 0, 2), (2, 0, 3), (1, 1, 4), (2, 2, -6)]]
    model = check_filtration(grades, boundary)
    assert model.interval(1, 1).smith_factors == [[], [1]]
    assert model.interval(1, 3).smith_factors == [[], [1, 12]]


def test_large_signed_residual():
    # Canceling the middle pair leaves a connection of magnitude MAX**2.
    grades = [[0, 1], [1, 2]]
    boundary = [[], [(0, 0, MAX), (1, 0, 1), (1, 1, MAX)]]
    model = check_filtration(grades, boundary)
    assert model.active_grades == [0, 2]
    assert [abs(a) for _, _, a in model.boundary[1]] == [MAX**2]
    assert model.interval(0, 2).smith_factors == [[], [1, MAX**2]]
    assert model.interval(0, 2).torsion == [[MAX**2], []]


def test_duplicate_grades_and_cancelled_upward_entries():
    grades = [[0, 0, 3], [2, 0], [3]]
    boundary = [[], [(0, 0, -2), (1, 0, 3), (2, 0, MAX), (2, 0, MIN),
                     (2, 0, 1), (0, 1, 4), (1, 1, -6)], [(0, 0, 2), (1, 0, 1)]]
    model = check_filtration(grades, boundary, extra=(-1, 1, 4))
    assert model.interval(0, 0).torsion == [[2], [], []]
    assert model.interval(0, 3).betti == [2, 0, 0]


def random_filtered_complex(random):
    grades = [[] for _ in range(random.randrange(2, 6))]
    pairs = [[] for _ in grades]
    for d, group in enumerate(grades):
        group.extend(random.randrange(4) for _ in range(random.randrange(2)))
        if d:
            for _ in range(random.randrange(3)):
                lower = random.randrange(4)
                pairs[d].append((len(grades[d-1]), len(group), random.choice([-6, -1, 1, 2, 5])))
                grades[d-1].append(lower)
                group.append(random.randrange(lower, 4))
    matrices = [[[0] * len(group) for _ in range(len(grades[d-1]) if d else 0)]
                for d, group in enumerate(grades)]
    for d, entries in enumerate(pairs):
        for i, j, a in entries:
            matrices[d][i][j] = a
    # Filtration-preserving unimodular basis changes scramble the
    # boundary without changing the homology of any subquotient.
    for d, group in enumerate(grades):
        if len(group) < 2:
            continue
        for _ in range(3 * len(group)):
            i, j = random.sample(range(len(group)), 2)
            if group[i] < group[j]:
                i, j = j, i
            a = random.choice([-2, -1, 1, 2])
            for row in matrices[d]:
                row[i] += a * row[j]
            if d+1 < len(grades):
                matrix = matrices[d+1]
                matrix[j] = [x - a*y for x, y in zip(matrix[j], matrix[i])]
    boundary = []
    for matrix in matrices:
        entries = [(i, j, a) for i, row in enumerate(matrix) for j, a in enumerate(row) if a]
        random.shuffle(entries)
        boundary.append(entries)
    return grades, boundary


def test_random_integral_filtrations():
    random = Random(235)
    for _ in range(100):
        grades, boundary = random_filtered_complex(random)
        check_filtration(grades, boundary, extra=(-1, 4))


@pytest.mark.parametrize("grades,boundary", [
    ([[0]], []),
    ([[0]], [[(0, 0, 1)]]),
    ([[0], [0]], [[], [(0, 1, 1)]]),
    ([[2], [1]], [[], [(0, 0, 1)]]),
    ([[0], [1], [2]], [[], [(0, 0, 6)], [(0, 0, 5)]]),
])
def test_invalid_filtration(grades, boundary):
    for fn in (flow.integral_filtration, flow.integral_by_grade):
        with pytest.raises((ValueError, IndexError)):
            fn(grades, boundary)
