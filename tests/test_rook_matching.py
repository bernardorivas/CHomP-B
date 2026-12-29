"""Compare cubical matching with the full padded-grid construction."""

from collections import Counter
from itertools import combinations_with_replacement, product
from math import prod
from pathlib import Path
from random import Random
from runpy import run_path

import pytest

import chomp_b as flow
from test_filtered import persistence_ranks


def signature(group):
    return group.betti, group.boundary_ranks, group.torsion, group.smith_factors


def compare_field(ordinary, matching, prime):
    reference = ordinary.connection_matrix(prime)
    reduced = matching.connection_matrix(prime)
    assert reduced.betti_by_grade == reference.betti_by_grade
    assert reduced.counts == list(map(len, reduced.grades))
    assert len(reduced.boundary) == len(ordinary.grades)
    assert reduced.boundary[0] == []
    for d, entries in enumerate(reduced.boundary[1:], 1):
        for i, j, a in entries:
            assert 0 <= i < reduced.counts[d-1] and 0 <= j < reduced.counts[d]
            assert reduced.grades[d-1][i] < reduced.grades[d][j]
            assert 0 < a < prime
    assert flow.betti_numbers(reduced.counts, reduced.boundary, prime) == [
        1, *([0] * (len(ordinary.grades) - 1))
    ]
    # The bases can differ. Compare every interval and the rank of every
    # inclusion between sublevels using the two small connection matrices.
    levels = sorted(reference.betti_by_grade)
    assert persistence_ranks(reduced.grades, reduced.boundary, prime, levels) == (
        persistence_ranks(reference.grades, reference.boundary, prime, levels)
    )


def compare_integral(ordinary, matching):
    reference = ordinary.integral_by_grade()
    reduced = matching.integral_by_grade()
    assert {k: signature(v) for k, v in reduced.items()} == {
        k: signature(v) for k, v in reference.items()
    }
    full = ordinary.integral_filtration()
    model = matching.integral_filtration()
    assert model.levels == full.levels == sorted(reference)
    for a, b in combinations_with_replacement(model.levels, 2):
        assert signature(model.interval(a, b)) == signature(full.interval(a, b))
    return model


def compare(ordinary, matching, primes=(2, 3, 5)):
    # A pair removes one source and one target of the same grade.
    assert len(ordinary.grades) == len(matching.grades) == len(matching.pair_grades)
    assert matching.pair_grades[0] == []
    pairs = [Counter(row) for row in matching.pair_grades] + [Counter()]
    for d, row in enumerate(ordinary.grades):
        assert Counter(row) == Counter(matching.grades[d]) + pairs[d] + pairs[d+1]
    for prime in primes:
        compare_field(ordinary, matching, prime)
    if hasattr(flow, "integral_homology"):
        return compare_integral(ordinary, matching)


@pytest.mark.parametrize("boxes", [[4], [8], [4, 6], [6, 4], [4, 4, 4], [4, 6, 4]])
def test_arbitrary_top_grades(boxes):
    random = Random(346)
    for _ in range(8):
        top = [random.choice([-17, -1, 0, 4, 100]) for _ in range(prod(boxes))]
        compare(flow.rook_complex(boxes, top), flow.rook_matching(boxes, top))


@pytest.mark.parametrize("boxes", [[4], [4, 6], [4, 4, 4], [4, 4, 4, 4]])
def test_constant_grade(boxes):
    top = [-23] * prod(boxes)
    ordinary = flow.rook_complex(boxes, top)
    matching = flow.rook_matching(boxes, top, max_cells=prod(2*n for n in boxes))
    compare(ordinary, matching)
    assert matching.grades == [[-23]] + [[] for _ in boxes]


@pytest.mark.parametrize("index", [0, 3, 4, 20, 23])
def test_flattened_wrap_and_fringe(index):
    # A low-grade fringe box can influence retained faces even though
    # the fringe itself is absent from the ordinary subcomplex.
    boxes = [4, 6]
    top = [(1 << 63) - 1] * prod(boxes)
    top[index] = -(1 << 63)
    ordinary = flow.rook_complex(boxes, top)
    matching = flow.rook_matching(boxes, top)
    compare(ordinary, matching, primes=(2, 2147483647))
    assert sum(row.count(top[index]) for row in ordinary.grades) > 0


def test_signed_scalar_connection():
    # Two lower components are joined by a single higher interval.
    top = [0, 2, 1, 3]
    ordinary = flow.rook_complex([4], top)
    matching = flow.rook_matching([4], top)
    compare(ordinary, matching)
    for prime in (3, 5):
        matrix = matching.connection_matrix(prime)
        assert matrix.counts == [2, 1]
        assert {matrix.grades[0][i] for i, _, _ in matrix.boundary[1]} == {0, 1}
        reference = ordinary.connection_matrix(prime)
        signs = {matrix.grades[0][i]: a for i, _, a in matrix.boundary[1]}
        assert signs == {reference.grades[0][i]: a for i, _, a in reference.boundary[1]}
        assert signs == {0: 1, 1: prime - 1}


def test_winding_torsion():
    example = run_path(str(Path(__file__).resolve().parents[1] / "examples" / "winding.py"))
    tube, solid = example["thickened_pair"]()
    boxes = [14, 14, 4]
    top = []
    for z, y, x in product(range(4), range(14), range(14)):
        point = (x, y, z)
        if x == 13 or y == 13 or z == 3:
            top.append(3)
        else:
            top.append(0 if point in tube else 1 if point in solid else 2)
    matching = flow.rook_matching(boxes, top)
    model = compare(example["top_cell_example"](), matching)
    if model is not None:
        assert model.interval(1, 1).torsion == [[], [2], [], []]
        assert model.interval(0, 2).betti == [1, 0, 0, 0]


@pytest.mark.parametrize("spec,index", [
    ("X :", 0), ("X : X", 1), ("X : ~X", 1),
    ("X : ~Y : E\nY : X : E", 0),
    ("X : ~Z : E\nY : X : E\nZ : Y : E", 0),
])
@pytest.mark.parametrize("backend", ["python", "chomp_b"])
def test_dsgrn_adapters(spec, index, backend):
    if backend == "python":
        pytest.importorskip("pychomp")
    dsgrn = pytest.importorskip("DSGRN")
    network = dsgrn.Network(spec, sink_threshold="none")
    parameter = dsgrn.ParameterGraph(network).parameter(index)
    _, graph, graded = dsgrn.Blowup.ConleyMorseGraph(parameter, backend=backend)
    direct = flow.rook_matching_from_graph(graph)
    from_grade = flow.rook_matching_from_dsgrn(graded)
    compare(flow.rook_from_graph(graph), direct)
    compare(flow.rook_from_dsgrn(graded), from_grade)
    assert direct.grades == from_grade.grades
    assert direct.pair_grades == from_grade.pair_grades
    limit = graph.complex().size() - 1
    with pytest.raises(ValueError):
        flow.rook_matching_from_graph(graph, max_cells=limit)
    with pytest.raises(ValueError):
        flow.rook_matching_from_dsgrn(graded, max_cells=limit)


@pytest.mark.parametrize("boxes,top", [
    ([], []), ([0], []), ([2], [0, 1]), ([5], [0] * 5), ([4, 3], [0] * 12),
    ([4], [0] * 3), ([4], [0] * 5),
])
def test_invalid_grid(boxes, top):
    with pytest.raises(ValueError):
        flow.rook_matching(boxes, top)


def test_invalid_limit_and_field():
    with pytest.raises(ValueError):
        flow.rook_matching([4, 4], [0] * 16, max_cells=63)
    with pytest.raises(OverflowError):
        flow.rook_matching([1 << 63], [])
    matching = flow.rook_matching([4], [0, 1, 0, 2])
    with pytest.raises(ValueError):
        matching.connection_matrix(9)
