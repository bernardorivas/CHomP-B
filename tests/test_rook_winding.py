"""Torsion for a top-cell minimum filtration, with arbitrary grades."""

from pathlib import Path
from runpy import run_path

import pytest

import chomp_b as flow


example = run_path(str(Path(__file__).resolve().parents[1] / "examples" / "winding.py"))
thickened_pair = example["thickened_pair"]


def test_tube_geometry():
    tube, solid = thickened_pair()
    assert tube < solid and (len(tube), len(solid)) == (88, 480)
    neighbors = {
        u: {v for v in tube if sum(abs(x-y) for x, y in zip(u, v)) == 1}
        for u in tube
    }
    assert all(len(row) == 2 for row in neighbors.values())
    # Start on a straight segment, so the two attached faces are opposite.
    path = [(1, 0, 0), (2, 0, 0)]
    assert neighbors[path[0]] == {(0, 0, 0), path[1]}
    while len(path) < len(tube):
        nxt, = neighbors[path[-1]] - {path[-2]}
        path.append(nxt)
    assert set(path) == tube and path[-1] == (0, 0, 0)

    # Along this cycle only consecutive cubes and cubes separated by
    # a single bend meet. For the latter the intersection belongs to
    # the middle cube, since the steps along the two axes commute.
    n = len(path)
    for i, u in enumerate(path):
        for j in range(i + 1, n):
            v = path[j]
            if max(abs(x-y) for x, y in zip(u, v)) <= 1:
                assert min(j-i, n+i-j) <= 2

    # The centers have coordinates u + (1/2,1/2,1/2). Count crossings
    # of the ray y=6, x>6 from inside the missing central column.
    winding = sum(v[1] - u[1] for u, v in zip(path, path[1:] + path[:1])
                  if u[0] >= 6 and {u[1], v[1]} == {5, 6})
    assert abs(winding) == 2


@pytest.mark.parametrize("prime", [2, 3, 5])
def test_padded_top_grades(prime):
    tube, solid = thickened_pair()

    ordinary = example["top_cell_example"]()
    # The fringe has a strictly higher grade. The inherited grade-one
    # chains therefore describe the solid relative to the tube.
    relative = flow.cubical_pair(3, solid, relative=tube)
    assert [row.count(1) for row in ordinary.grades] == relative.counts
    assert relative.counts == [416, 1280, 1256, 392]
    expected = [0, 1, 1, 0] if prime == 2 else [0, 0, 0, 0]
    assert relative.betti_numbers(prime) == expected
    matrix = ordinary.connection_matrix(prime)
    assert matrix.betti_by_grade == {0: [1, 1, 0, 0], 1: expected, 2: [0, 0, 1, 0]}
    assert flow.betti_numbers(matrix.counts, matrix.boundary, prime) == [1, 0, 0, 0]


@pytest.mark.skipif(not hasattr(flow, "integral_homology"), reason="Integer module disabled")
def test_integral_winding_and_interval():
    solid, loop = example["winding_pair"]()
    thin = flow.cubical_cell_pair(3, solid, loop).integral_homology()
    tube, region = thickened_pair()
    thick = flow.cubical_pair(3, region, tube).integral_homology()
    chains = example["top_cell_example"]()
    local = chains.integral_by_grade()
    model = chains.integral_filtration()
    assert model.levels == [0, 1, 2]
    for h in [thin, thick, local[1], model.interval(1, 1)]:
        assert h.betti == [0, 0, 0, 0]
        assert h.torsion == [[], [2], [], []]
        assert h.betti_mod(2) == [0, 1, 1, 0]
        assert h.betti_mod(5) == [0, 0, 0, 0]
    assert thick.smith_factors == local[1].smith_factors == model.interval(1, 1).smith_factors
    for a, b in [(0, 0), (0, 1), (0, 2), (1, 2), (2, 2)]:
        assert not any(model.interval(a, b).torsion)
    assert model.interval(0, 2).betti == [1, 0, 0, 0]
