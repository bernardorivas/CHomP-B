from collections import Counter
import fileinput
from itertools import combinations

import pychomp as p

# Read a path passed on the command line, or stdin when no path is given.
with fileinput.input() as lines:
    data = [line.strip() for line in lines]
assert "ring 1 1 0" in data
assert "relative_square 0 0 1" in data
assert "torus 1 2 1" in data
h1 = sorted(line for line in data if line.startswith("H1 "))
assert h1 == ["H1 -1 x+1", "H1 1 x-1"]
seam, = [line for line in data if line.startswith("periodic_edge ")]
terms = list(map(int, seam.split()[1:]))
assert set(zip(terms[::3], terms[1::3], terms[2::3])) == {(1, 0, 1), (0, 0, -1)}
ring = [(x, y) for y in range(3) for x in range(3) if (x, y) != (1, 1)]
assert p.CubicalHomology(ring) == [1, 1, 0]
grid = p.CubicalComplex([5, 5])
occupied = {grid.cell_index(c, 3): (5 * (c[0] + 3 * c[1]) + 2) % 9 for c in ring}
closed = grid.closure(set(occupied))
# The sentinel exceeds every occupied grade, so padding and the hole cannot
# affect a minimum on the closure of the ring.
grading = p.construct_grading(grid, lambda cell: occupied.get(cell, 9))
addresses = {}
signed = {}
counts = Counter()
for line in data:
    if not line.startswith("cell "):
        continue
    a, x, y, shape, d, grade, *bd = map(int, line.split()[1:])
    assert a == 4 * ((x + 1) + 5 * (y + 1)) + shape
    addresses[a] = cell = grid.cell_index([x, y], shape)
    incident = [occupied[top] for top in grid.topstar(cell) if top in occupied]
    assert grade == min(incident) == grading(cell), (x, y, shape, grade, incident)
    signed[a] = dict(zip(bd[::2], bd[1::2]))
    counts[d] += 1
assert len(set(addresses.values())) == len(addresses) == 48
assert set(addresses.values()) == closed
assert counts == {0: 16, 1: 24, 2: 8}
for a, index in addresses.items():
    assert grid.boundary({index}) == {addresses[b] for b, z in signed[a].items() if z % 2}
assert signed[27] == {26: 1, 30: -1, 25: -1, 45: 1}
print("All 48 ring cells and boundaries correspond after ignoring orientation.")
print("All 48 ring grades agree with incident occupied minima and PyCHomP construct_grading.")
# The x reflection preserves mod-2 boundaries and reverses the loop orientation.
reflected = {}
for a, i in addresses.items():
    x, y = grid.coordinates(i)
    shape = grid.cell_shape(i)
    reflected[i] = grid.cell_index([3 - x - (shape & 1), y], shape)
assert set(reflected.values()) == closed
for i in closed:
    assert grid.boundary({reflected[i]}) == {reflected[j] for j in grid.boundary({i})}
tower = p.ConnectionMatrixTower(p.GradedComplex(grid, lambda i: int(i not in closed)))
cm = tower[-1]
generator, = [i for i in cm.complex()(1) if cm.value(i) == 0]
cycle = {generator}
for reduced in reversed(tower[1:]):
    cycle = reduced.complex().lift(cycle)
assert cycle <= closed and not grid.boundary(cycle)
difference = cycle ^ {reflected[i] for i in cycle}
# The chosen cycle representative can vary with the Morse matching.
assert any(grid.boundary(set(filling)) == difference
           for n in range(len(occupied) + 1) for filling in combinations(occupied, n))
print("Identity and reflection agree on the lifted F2 H1 generator modulo boundaries.")
print("Identity and reflection on H1 over F5 give", h1)

# A filtration with grade zero on the boundary, grade one on the square,
# and grade two elsewhere realizes the relative chain group in grade one.
square = p.CubicalComplex([3, 3])
face = square.cell_index([0, 0], 3)
boundary = square.closure({face}) - {face}
graded = p.GradedComplex(square, lambda i: 0 if i in boundary else 1 if i == face else 2)
cm = p.ConnectionMatrix(graded)
assert cm.count()[0] == [1, 1, 0] and cm.count()[1] == [0, 0, 1]
column, = [i for i in cm.complex() if cm.value(i) == 1]
assert len(cm.complex().boundary({column})) == 1
assert all(cm.value(i) == 0 for i in cm.complex().boundary({column}))
print("The relative square has grade-one counts", cm.count()[1], "and a connecting boundary into grade zero.")
periodic = p.CubicalComplex([2, 2])
edge = periodic.cell_index([1, 0], 1)
endpoints = {tuple(periodic.coordinates(i)) for i in periodic.boundary({edge})}
assert endpoints == {(1, 0), (0, 1)}
print("PyCHomP raw seam endpoints are", endpoints)
