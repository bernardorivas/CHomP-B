"""Verify the cubical double winding and the resulting filtered complex."""

from collections import defaultdict
from pathlib import Path
from runpy import run_path

import pytest

import chomp_b as flow


def generators():
    path = Path(__file__).resolve().parents[1] / "examples" / "winding.py"
    return run_path(str(path))["winding_pair"]()


def test_winding_number():
    _, edges = generators()
    neighbors = defaultdict(list)
    for lower, mask in edges:
        assert mask in (1, 2, 4)
        upper = lower.copy()
        upper[mask.bit_length() - 1] += 1
        neighbors[tuple(lower)].append(tuple(upper))
        neighbors[tuple(upper)].append(tuple(lower))
    assert all(len(row) == 2 for row in neighbors.values())
    start = current = next(iter(neighbors))
    previous = None
    winding = 0
    # Count oriented crossings of the ray y=2.5, x>3 in projection.
    for step in range(len(edges)):
        u, v = neighbors[current]
        target = u if v == previous else v
        if current[0] > 3 and {current[1], target[1]} == {2, 3}:
            winding += target[1] - current[1]
        previous, current = current, target
        assert (current == start) == (step + 1 == len(edges))
    assert abs(winding) == 2


@pytest.mark.parametrize("prime", [2, 3, 5, 7])
def test_relative_and_filtered_homology(prime):
    solid, loop = generators()
    x = flow.cubical_cell_pair(3, solid)
    a = flow.cubical_cell_pair(3, loop)
    pair = flow.cubical_cell_pair(3, solid, relative=loop)
    assert x.betti_numbers(prime) == a.betti_numbers(prime) == [1, 1, 0, 0]
    expected = [0, 1, 1, 0] if prime == 2 else [0, 0, 0, 0]
    assert pair.betti_numbers(prime) == expected
    # Independently compute the relative group as a filtration quotient.
    grades = [[int(cell not in lower) for cell in cells] for cells, lower in zip(x.cells, a.cells)]
    matrix = flow.connection_matrix(grades, x.boundary, prime)
    assert matrix.betti_by_grade == {0: [1, 1, 0, 0], 1: expected}
    assert len(matrix.boundary[2]) == (1 if prime == 2 else 0)
    assert flow.betti_numbers(matrix.counts, matrix.boundary, prime) == x.betti_numbers(prime)


def test_winding_pychomp():
    pychomp = pytest.importorskip("pychomp")
    solid, loop = generators()
    grid = pychomp.CubicalComplex([8, 8, 3])

    def closure(generators):
        return grid.closure({grid.cell_index(origin, mask) for origin, mask in generators})

    x, a = closure(solid), closure(loop)
    assert a < x and (len(x), len(a)) == (480, 88)
    graded = pychomp.GradedComplex(grid, lambda i: 0 if i in a else 1 if i in x else 2)
    matrix = pychomp.ConnectionMatrix(graded)
    assert matrix.count()[1] == [0, 1, 1, 0]
    source, = [i for i in matrix.complex()(2) if matrix.value(i) == 1]
    target, = matrix.complex().boundary({source})
    assert matrix.value(target) == 0


def test_winding_cmgdb():
    cmgdb = pytest.importorskip("CMGDB")
    solid, loop = generators()
    pair = flow.cubical_cell_pair(3, solid, relative=loop)
    assert pair.counts == [52, 164, 144, 32]
    identity = [[(i, i, 1) for i in range(n)] for n in pair.counts]
    reference = cmgdb.ComputeRelativeShiftClass(pair.counts, pair.boundary, identity)
    assert reference["homology_dimensions"] == pair.betti_numbers(5) == [0, 0, 0, 0]
    assert reference["shift_class"] == ["0"] * 4
