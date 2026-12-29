"""Run with the candidate _chomp extension on PYTHONPATH.

Use --direct to check the specialized ungraded matching as well.
"""

import argparse
from itertools import product
from math import comb

import _chomp as chomp


def rank(columns):
    """Column rank over F_2, using independent bitset elimination."""
    pivots = {}
    for column in columns:
        value = sum(1 << cell for cell in column)
        while value:
            pivot = value.bit_length() - 1
            if pivot not in pivots:
                pivots[pivot] = value
                break
            value ^= pivots[pivot]
    return len(pivots)


def betti(complex_):
    ranks = []
    for d in range(complex_.dimension() + 1):
        columns = [complex_.boundary({x}) for x in complex_(d)]
        assert all(not complex_.boundary(col) for col in columns)
        ranks.append(rank(columns))
    ranks.append(0)
    return [count - ranks[d] - ranks[d+1] for d, count in enumerate(complex_.count())]


def check(boxes, direct):
    c = chomp.CubicalComplex(boxes)
    d = len(boxes)
    expected = [comb(d, k) for k in range(d+1)]
    assert betti(c) == expected, boxes
    reduced = chomp.MorseComplex(c)
    assert betti(reduced) == expected, boxes
    for cell in reduced:
        assert c.boundary(reduced.lift({cell})) == reduced.lift(reduced.boundary({cell}))
    result = chomp.Homology(c)
    assert result.count() == expected, boxes
    assert all(not result.boundary({cell}) for cell in result)
    graded = chomp.GradedComplex(c, lambda cell: 0)
    assert chomp.ConnectionMatrix(graded).count() == {0: [1] + [0]*d}
    if direct:
        matching = chomp.CubicalMorseMatching(c)
        for x in c:
            y = matching.mate(x)
            assert matching.mate(y) == x, (boxes, x, y)
            if y != x:
                assert y in c.boundary({x}) or x in c.boundary({y})
            if c.rightfringe(x):
                assert y == x
        assert sorted(x for x in c if matching.mate(x) == x) == sorted(
            x for cell in reduced for x in reduced.include({cell})
        )


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("--direct", action="store_true")
    args = parser.parse_args()
    cases = [boxes for d in range(4) for boxes in product(range(1, 5), repeat=d)]
    cases.extend([(2, 2, 2, 2), (1, 3, 2, 1), (3, 2, 1, 2), (2, 1, 2, 1, 1)])
    for boxes in cases:
        check(boxes, args.direct)
    print(f"Passed {len(cases)} wrapped cubical complexes")
