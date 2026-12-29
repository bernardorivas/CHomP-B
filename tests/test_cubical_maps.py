"""Signed cubical incidences, relative chains and induced maps."""

import pytest

import chomp_b as flow


def ring():
    cubes = [[x, y] for x in range(3) for y in range(3) if (x, y) != (1, 1)]
    return flow.cubical_pair(2, cubes)


def reflection(pair, width):
    """Reflect in x = width/2, reversing orientation exactly when x has extent."""
    entries = []
    for cells in pair.cells:
        rows = {(tuple(lower), mask): i for i, (lower, mask) in enumerate(cells)}
        matrix = []
        for j, ((x, y), mask) in enumerate(cells):
            extends_x = mask & 1
            target = ((width - x - extends_x, y), mask)
            matrix.append((rows[target], j, -1 if extends_x else 1))
        entries.append(matrix)
    return entries


@pytest.mark.parametrize("prime", [2, 3, 5])
def test_ring_reflection(prime):
    pair = ring()
    assert pair.counts == [16, 24, 8]
    assert pair.betti_numbers(prime) == [1, 1, 0]
    result = pair.homology(prime, chain_map=reflection(pair, 3))
    assert result.betti == [1, 1, 0]
    assert result.induced_maps == [[[1]], [[prime - 1]], []]

    # Forgetting orientations gives a chain map only in characteristic two.
    unsigned = [[(i, j, 1) for i, j, _ in block] for block in reflection(pair, 3)]
    if prime == 2:
        assert pair.homology(prime, unsigned).induced_maps == result.induced_maps
    else:
        with pytest.raises(ValueError, match="chain map"):
            pair.homology(prime, unsigned)


def test_ring_reflection_agrees_with_cmgdb():
    cmgdb = pytest.importorskip("CMGDB")
    pair = ring()
    chain_map = reflection(pair, 3)
    actual = pair.homology(5, chain_map)
    reference = cmgdb.ComputeRelativeShiftClass(pair.counts, pair.boundary, chain_map)
    assert reference["coefficient_field"] == 5
    assert reference["homology_dimensions"] == actual.betti
    assert reference["shift_class"] == ["x-1", "x+1", "0"]
    # CMGDB returns balanced representatives and chomp_b returns residues.
    residues = [[[entry % 5 for entry in row] for row in block]
                for block in reference["induced_maps"]]
    assert actual.induced_maps == residues


def test_square_relative_to_its_boundary():
    square = ([0, 0], 3)
    edges = [([0, 0], 1), ([0, 1], 1), ([0, 0], 2), ([1, 0], 2)]
    pair = flow.cubical_cell_pair(2, [square], relative=edges)
    assert pair.cells == [[], [], [square]]
    assert pair.boundary == [[], [], []]
    assert pair.betti_numbers(3) == [0, 0, 1]
    assert pair.homology(3, reflection(pair, 1)).induced_maps == [[], [], [[2]]]


def test_relative_projection_and_signed_incidence():
    # Removing the left interval also removes the shared vertex.
    pair = flow.cubical_pair(1, [[0], [-1], [0]], relative=[[-1]])
    assert pair.cells == [[([1], 0)], [([0], 1)]]
    assert pair.boundary == [[], [(0, 0, -1)]]
    assert pair.betti_numbers(5) == [0, 0]
    assert flow.cubical_pair(1, [[0], [-1]], relative=[[0], [-1]]).counts == [0, 0]


def test_empty_point_and_mask_limits():
    assert flow.cubical_pair(3, []).betti_numbers(2) == [0, 0, 0, 0]
    assert flow.cubical_pair(0, [[]]).cells == [[([], 0)]]
    last = flow.cubical_cell_pair(64, [([0] * 64, 1 << 63)], max_cells=3)
    assert last.counts == [2, 1] + [0] * 63
    assert last.betti_numbers(5) == [1] + [0] * 64


def test_invalid_cubical_inputs():
    with pytest.raises(ValueError):
        flow.cubical_pair(2, [[0]])
    with pytest.raises(ValueError):
        flow.cubical_cell_pair(2, [([0, 0], 4)])
    with pytest.raises(ValueError):
        flow.cubical_pair(1, [[0]], relative=[[1]])
    with pytest.raises(OverflowError):
        flow.cubical_pair(1, [[2**63 - 1]])
    # The budget counts all nine faces of the square, even in a zero quotient.
    with pytest.raises(ValueError, match="max_cells"):
        flow.cubical_pair(2, [[0, 0]], relative=[[0, 0]], max_cells=8)
    with pytest.raises(ValueError, match="max_cells"):
        flow.cubical_pair(64, [[0] * 64])
