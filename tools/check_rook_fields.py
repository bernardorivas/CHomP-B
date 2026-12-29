"""Compare interval homology across fields on small DSGRN wall labelings."""

import argparse
from itertools import combinations_with_replacement

import DSGRN
import pychomp
import chomp_b as flow

from check_wall_labels import masks


def reference_matrix(graded):
    matrix = pychomp.ConnectionMatrix(graded)
    cells = matrix.complex()
    groups = [list(cells(d)) for d in range(cells.dimension() + 1)]
    grades = [[matrix.value(x) for x in group] for group in groups]
    boundary = [[]]
    for d in range(1, len(groups)):
        rows = {x: i for i, x in enumerate(groups[d - 1])}
        boundary.append([(rows[y], j, 1) for j, x in enumerate(groups[d])
                         for y in cells.boundary({x})])
    return grades, boundary


def intervals(grades, boundary, prime, levels=None):
    # A different basis may change the individual reduced columns.
    # Compare all subquotients supported on an interval of surviving grades.
    if levels is None:
        levels = sorted({g for group in grades for g in group})
    result = {}
    for a, b in combinations_with_replacement(levels, 2):
        selected = [[j for j, g in enumerate(group) if a <= g <= b] for group in grades]
        positions = [{j: k for k, j in enumerate(indices)} for indices in selected]
        quotient = [[]]
        for d in range(1, len(grades)):
            rows, cols = positions[d - 1], positions[d]
            quotient.append([(rows[i], cols[j], value) for i, j, value in boundary[d]
                             if i in rows and j in cols])
        result[a, b] = flow.betti_numbers(list(map(len, selected)), quotient, prime)
    return result


def check(counts, labels):
    _, graph, graded = DSGRN.Blowup.ConleyMorseGraph(
        num_thresholds=counts, labelling=labels, level=3, backend="cpp")
    cells = graded.complex()
    chains = flow.rook_from_graph(graph)
    matching = flow.rook_matching_from_graph(graph)
    for d, row in enumerate(chains.grades):
        assert row == [graded.value(x) for x in cells(d) if not cells.rightfringe(x)]
    reference = intervals(*reference_matrix(graded), 2)
    differences = []
    for p in (2, 3, 5):
        matrix = chains.connection_matrix(p)
        current = intervals(matrix.grades, matrix.boundary, p)
        reduced = matching.connection_matrix(p)
        assert matrix.betti_by_grade == reduced.betti_by_grade
        assert current == intervals(reduced.grades, reduced.boundary, p), (counts, labels, p)
        if p == 2:
            assert current == reference, (counts, labels, current, reference)
        elif current != reference:
            differences.append((counts, labels, p))
    return len(reference), differences


def wall_grids(extended):
    grids = [[k] for k in range(7 if extended else 4)]
    grids += [[0, 0], [0, 1], [1, 0], [0, 2], [2, 0], [1, 1]]
    grids += [[0, 1, 1], [1, 0, 1], [1, 1, 0]]
    if extended:
        grids += [[1, 2], [2, 1]]
    return grids


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--extended", action="store_true",
                        help="Include six scalar thresholds and both 2 by 3 grids.")
    args = parser.parse_args()
    grids = wall_grids(args.extended)
    total = interval_count = 0
    differences = []
    for counts in grids:
        for labels in masks(counts):
            n, found = check(counts, labels)
            interval_count += n
            total += 1
            differences.extend(found)
        print("Checked threshold counts", counts, flush=True)
    print("Wall labelings", total)
    print("Intervals compared against PyCHomP over F2", interval_count)
    print("Differences from F2 across F3 and F5", len(differences))
    for example in differences[:5]:
        print("Threshold counts, labels and prime", example)


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("This check requires Python assertions.")
    main()
