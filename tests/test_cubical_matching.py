"""Verify ordinary and relative cubical matching against signed chains."""

from collections import Counter
from itertools import combinations_with_replacement, product
from pathlib import Path
from random import Random
from runpy import run_path

import pytest

import chomp_b as flow
from test_filtered import persistence_ranks
from test_integral_filtered import signature, subquotient


def check_matching(pair, grades=None):
    before = pair.cells, pair.boundary, pair.counts
    if grades is None:
        result = pair.matching()
        grades = [[0] * n for n in pair.counts]
    else:
        result = pair.matching(grades)
    levels = sorted({g for row in grades for g in row})
    assert len(result.grades) == len(result.pair_grades) == len(grades)
    assert result.pair_grades[0] == []
    pairs = [Counter(row) for row in result.pair_grades] + [Counter()]
    for d, row in enumerate(grades):
        assert Counter(row) == Counter(result.grades[d]) + pairs[d] + pairs[d+1]

    for prime in (2, 3, 5):
        reference = flow.connection_matrix(grades, pair.boundary, prime)
        reduced = result.connection_matrix(prime)
        assert reduced.betti_by_grade == reference.betti_by_grade
        assert reduced.counts == list(map(len, reduced.grades))
        assert reduced.boundary[0] == []
        for d, entries in enumerate(reduced.boundary[1:], 1):
            for i, j, a in entries:
                assert 0 <= i < reduced.counts[d-1] and 0 <= j < reduced.counts[d]
                assert reduced.grades[d-1][i] < reduced.grades[d][j]
                assert 0 < a < prime
        assert flow.betti_numbers(reduced.counts, reduced.boundary, prime) == pair.betti_numbers(prime)
        # Compare intervals and persistent inclusion ranks, allowing the
        # two reductions to use different bases of the same groups.
        assert persistence_ranks(reduced.grades, reduced.boundary, prime, levels) == (
            persistence_ranks(reference.grades, reference.boundary, prime, levels)
        )

    if hasattr(flow, "integral_homology"):
        local = result.integral_by_grade()
        model = result.integral_filtration()
        assert model.levels == sorted(local) == levels
        for a, b in combinations_with_replacement(levels, 2):
            counts, boundary = subquotient(grades, pair.boundary, a, b)
            reference = flow.integral_homology(counts, boundary)
            assert signature(model.interval(a, b)) == signature(reference)
            if a == b:
                assert signature(local[a]) == signature(reference)
        if levels:
            assert signature(model.interval(levels[0], levels[-1])) == signature(pair.integral_homology())
    assert (pair.cells, pair.boundary, pair.counts) == before
    return result


@pytest.mark.parametrize("pair", [
    flow.cubical_pair(0, []),
    flow.cubical_pair(0, [[]]),
    flow.cubical_pair(3, []),
    flow.cubical_pair(1, [[0], [-1], [0]], relative=[[-1]]),
    flow.cubical_pair(1, [[0], [-1]], relative=[[0], [-1]]),
    flow.cubical_pair(2, [[x, y] for x, y in product(range(3), repeat=2) if (x, y) != (1, 1)]),
    flow.cubical_cell_pair(2, [([0, 0], 3)], relative=[
        ([0, 0], 1), ([0, 1], 1), ([0, 0], 2), ([1, 0], 2)
    ]),
    flow.cubical_cell_pair(64, [([0] * 64, 1 << 63)]),
])
def test_default_and_explicit_zero_grades(pair):
    default = check_matching(pair)
    explicit = check_matching(pair, [[0] * n for n in pair.counts])
    assert default.grades == explicit.grades
    assert default.pair_grades == explicit.pair_grades


def test_filtered_interval_and_relative_endpoints():
    pair = flow.cubical_pair(1, [[-1], [0]])
    # The middle edge identifies the first two vertices. The second
    # edge then joins their component to the remaining vertex.
    match = check_matching(pair, [[0, -3, 1], [0, 2]])
    assert match.pair_grades == [[], [0]]
    assert match.connection_matrix(5).betti_by_grade == {
        -3: [1, 0], 0: [0, 0], 1: [1, 0], 2: [0, 1]
    }
    relative = flow.cubical_cell_pair(1, [([0], 1)], relative=[([0], 0)])
    # Only the right endpoint remains, so the signed incidence is -1.
    match = check_matching(relative, [[-1], [2]])
    assert match.connection_matrix(5).boundary == [[], [(0, 0, 4)]]


def test_filtered_winding():
    example = run_path(str(Path(__file__).resolve().parents[1] / "examples" / "winding.py"))
    solid, loop = example["winding_pair"]()
    pair = flow.cubical_cell_pair(3, solid, relative=loop)
    result = check_matching(pair)
    assert result.connection_matrix(2).counts == [0, 1, 1, 0]
    assert result.connection_matrix(5).counts == [0, 0, 0, 0]
    full = flow.cubical_cell_pair(3, solid)
    lower = flow.cubical_cell_pair(3, loop)
    grades = [[int(cell not in row) for cell in cells] for cells, row in zip(full.cells, lower.cells)]
    filtered = check_matching(full, grades)
    assert filtered.connection_matrix(2).betti_by_grade[1] == [0, 1, 1, 0]
    if hasattr(flow, "integral_homology"):
        assert filtered.integral_filtration().interval(1, 1).torsion == [[], [2], [], []]


def test_random_filtrations():
    random = Random(548)
    levels = [-(1 << 63), -4, 1, (1 << 63) - 1]
    for dim in (1, 2, 3):
        for _ in range(12):
            cubes = [p for p in product(range(-1, 2), repeat=dim) if random.randrange(2)]
            relative = [p for p in cubes if random.randrange(4) == 0]
            pair = flow.cubical_pair(dim, cubes, relative=relative)
            grades = [[random.choice(levels) for _ in range(n)] for n in pair.counts]
            # Enforce the filtration condition on each surviving incidence.
            for d, entries in enumerate(pair.boundary[1:], 1):
                for i, j, _ in entries:
                    grades[d][j] = max(grades[d][j], grades[d-1][i])
            check_matching(pair, grades)


@pytest.mark.parametrize("grades", [
    [], [[0, 0]], [[0, 0], [0], []], [[0], [0]], [[0, 0], []],
    [[1, 0], [0]], [[0, 1], [0]],
])
def test_invalid_grades(grades):
    pair = flow.cubical_pair(1, [[0]])
    with pytest.raises(ValueError):
        pair.matching(grades)
    assert pair.betti_numbers(3) == [1, 0]


def test_invalid_prime():
    pair = flow.cubical_pair(1, [[0]])
    with pytest.raises(ValueError):
        pair.matching().connection_matrix(9)
