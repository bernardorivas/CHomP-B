"""Enumerate one-sided interior wall signs with all external faces inward."""

import argparse
from math import prod

import DSGRN as D
import pychomp


def masks(counts, codes=None):
    dim = len(counts)
    size = prod(k + 1 for k in counts)
    bits = []
    stride = 1
    for axis, k in enumerate(counts):
        for box in range(size):
            if (box // stride) % (k + 1) < k:
                bits.extend([(box, 1 << (axis + dim)), (box + stride, 1 << axis)])
        stride *= k + 1
    for code in range(1 << len(bits)) if codes is None else codes:
        labels = [0] * size
        for bit, (box, flag) in enumerate(bits):
            if code & (1 << bit):
                labels[box] |= flag
        yield labels


def check_scalar(labels, result):
    # A sign change occurs either inside an interval or across a threshold.
    # Inward outer signs force alternating sinks and sources, beginning and
    # ending at a sink. A source connects to its two immediate neighbors.
    graph, _, grading = result
    signs = [s for mask in labels for s in (-1 if mask & 1 else 1, 1 if mask & 2 else -1)]
    grades = [grading.value(x) for x in grading.complex()(1)]
    expected = [(grades[i], (1, 0) if a == 1 else (0, 1))
                for i, (a, b) in enumerate(zip(signs, signs[1:]), 1) if a != b]
    assert len(expected) == len(graph.vertices())
    assert dict(expected) == {v: graph.vertex_label(v)[2] for v in graph.vertices()}
    assert set(graph.edges()) == {(expected[i][0], expected[i + j][0])
                                  for i in range(1, len(expected), 2) for j in (-1, 1)}


def check_multidimensional(options, result):
    other, stg, graded = result
    ref, graph, grading = D.Blowup.ConleyMorseGraph(**options, backend="python")
    assert graph.adjacency_lists() == stg.adjacency_lists()
    assert ref.vertices() == other.vertices() and set(ref.edges()) == set(other.edges())
    assert all(ref.vertex_label(v) == other.vertex_label(v) for v in ref.vertices())
    assert all(ref.edge_label(u, v) == other.edge_label(u, v) for u, v in ref.edges())
    raw = D._dsgrn._rook_conley_morse(stg.blowup_grid_size, stg.adjacency_lists(),
                                      stg._native_gradients, options["prune_grad"])
    assert all(grading.value(i) == graded.value(i) == raw.grade(i) for i in grading.complex())
    matrix = pychomp.ConnectionMatrix(grading)
    cells = matrix.complex()
    assert list(raw.matrix_grades) == [matrix.value(i) for i in cells]
    assert all(raw.matrix_column(i) == cells.boundary({i}) for i in cells)


def run(counts):
    n = 0
    levels = range(1, 5) if len(counts) == 1 else [3]
    for labels in masks(counts):
        for level in levels:
            for prune in (False, True):
                options = dict(num_thresholds=counts, labelling=labels, level=level, prune_grad=prune)
                try:
                    result = D.Blowup.ConleyMorseGraph(**options, backend="cpp")
                    graph, stg, graded = result
                    matched, other, filtration = D.Blowup.ConleyMorseGraph(**options, backend="chomp_b")
                    assert graph.vertices() == matched.vertices()
                    assert set(graph.edges()) == set(matched.edges())
                    assert all(graph.vertex_label(v) == matched.vertex_label(v) for v in graph.vertices())
                    assert stg.adjacency_lists() == other.adjacency_lists()
                    assert all(graded.value(i) == filtration.value(i) for i in stg.complex())
                    if len(counts) == 1:
                        check_scalar(labels, result)
                    else:
                        check_multidimensional(options, result)
                except Exception as exc:
                    raise RuntimeError(options) from exc
                n += 1
    print("Threshold counts", counts, "passed", n, "computations", flush=True)
    return n


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("This check requires Python assertions.")
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--extended", action="store_true", help="Include both orientations of the 2 by 3 grid.")
    args = parser.parse_args()
    grids = [[k] for k in range(7)]
    grids += [[0, 0], [0, 1], [1, 0], [1, 1], [0, 1, 1], [1, 0, 1], [1, 1, 0]]
    if args.extended:
        grids += [[1, 2], [2, 1]]
    print("Total", sum(map(run, grids)))
