"""Checks for the optional Python bindings."""

import numpy as np
import pytest

import chomp_b as flow


def vector(values):
    return np.array(values, dtype=np.int64)


def test_reachability_through_transient_grade():
    comp = flow.flow_components([[0], [0], [1, 2], [2, 3, 0]])
    assert comp.grade == [0, 1, 2, 3]
    assert comp.recurrent == [True, False, True, True]
    order = comp.restrict(comp.recurrent)
    assert order.covers == [[], [], [0], [2]]
    assert order.rank == [0, 0, 1, 2]
    with pytest.raises(ValueError):
        comp.restrict([True])


@pytest.mark.parametrize("ascending", [True, False])
def test_rows_and_csr(ascending):
    comp = flow.flow_components([[0, 0], [3], [], [1], [1, 2]], ascending)
    offsets = vector([0, 2, 3, 3, 4, 6])
    targets = vector([0, 0, 3, 1, 1, 2])
    offsets.flags.writeable = targets.flags.writeable = False
    other = flow.csr_components(offsets, targets, ascending)
    assert (comp.grade, comp.recurrent, comp.dag) == (other.grade, other.recurrent, other.dag)
    assert len(comp.dag) == 4
    assert sum(comp.recurrent) == 2


def test_zero_and_isolated():
    assert flow.csr_components(vector([0]), vector([])).grade == []
    assert flow.flow_components([]).dag == []
    assert flow.extend_minimum([], []) == []
    assert flow.csr_components(vector([0, 0, 0]), vector([])).grade == [0, 1]
    assert flow.flow_components([[], []]).grade == [1, 0]


@pytest.mark.parametrize("offsets,targets", [
    ([], []), ([1], []), ([0, 1], []), ([0, 2, 1], [0]), ([0, -1, 1], [0])
])
def test_invalid_offsets(offsets, targets):
    with pytest.raises(ValueError):
        flow.csr_components(vector(offsets), vector(targets))


def test_target_bounds_and_layout():
    with pytest.raises(IndexError):
        flow.flow_components([[1]])
    for target in [-1, 1]:
        with pytest.raises(IndexError):
            flow.csr_components(vector([0, 1]), vector([target]))
    with pytest.raises(ValueError):
        flow.csr_components(vector([[0, 1]]), vector([0]))
    with pytest.raises(TypeError):
        flow.csr_components(vector([0, 1]), np.array([0], dtype=np.int32))
    with pytest.raises(TypeError):
        flow.csr_components(vector([0, 2]), vector([0, 1, 0])[::2])
    unaligned = np.ndarray((1,), dtype=np.int64, buffer=bytearray(9), offset=1)
    with pytest.raises(ValueError):
        flow.csr_components(vector([0, 1]), unaligned)


def test_extension():
    assert flow.extend_minimum([[3], [3, 4], [4]], [8, -1]) == [8, -1, -1, 8, -1]
    with pytest.raises(ValueError):
        flow.extend_minimum([[]], [5])
    with pytest.raises(IndexError):
        flow.extend_minimum([[0]], [5])
