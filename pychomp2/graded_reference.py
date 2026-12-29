"""Dump a deterministic comparison of the graded constructor and matrix."""
from itertools import product
import _chomp as chomp

for d in range(1, 4):
    for boxes in product(range(1, 5), repeat=d):
        c = chomp.CubicalComplex(boxes)
        for mode in range(4):
            def grade(x):
                if c.rightfringe(x):
                    return 10
                if mode == 0:
                    return 0
                if mode == 1:
                    return c.cell_dim(x)
                if mode == 2:
                    return sum(c.coordinates(x)) + c.cell_dim(x)
                return max((v+((c.cell_shape(x) >> i) & 1)
                            for i,v in enumerate(c.coordinates(x))), default=0)
            g = chomp.GradedComplex(c, grade)
            m = chomp.CubicalMorseMatching(g)
            matrix = chomp.ConnectionMatrix(g)
            cells = matrix.complex()
            print(boxes, mode, [m.mate(x) for x in c], cells.count(),
                  [matrix.value(x) for x in cells], [sorted(cells.boundary({x})) for x in cells])
