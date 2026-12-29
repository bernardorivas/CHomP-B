"""Two three-dimensional cubical pairs with integral torsion of order two."""

from itertools import product
import chomp_b as flow


def winding_pair():
    # Extrude a square annulus by one unit. The missing central columns
    # have x and y coordinates in {2, 3}.
    solid = [([x, y, 0], 7) for x in range(6) for y in range(6)
             if x not in (2, 3) or y not in (2, 3)]
    loop = []
    for low, high in [(0, 6), (1, 5)]:
        # Cut two edges from the east side of each concentric square.
        for t in range(low, high):
            loop.extend([([t, low, 0], 1), ([t, high, 0], 1), ([low, t, 0], 2)])
            if t not in (2, 3):
                loop.append(([high, t, 0], 2))

    # Cross-connect the two gaps. One path stays at z=0. The other
    # passes above it at z=1. The resulting single circle winds twice.
    loop.extend([([5, 2, 0], 2), ([5, 3, 0], 1), ([6, 3, 0], 2)])
    loop.extend([([6, 2, 0], 4), ([6, 2, 1], 2), ([5, 3, 1], 1),
                 ([5, 3, 1], 2), ([5, 4, 0], 4)])
    return solid, loop


def thickened_pair():
    # Double the scale of the loop and place an ordinary cube at each
    # lattice point along it. Both parts of this pair are full dimensional.
    _, edges = winding_pair()
    tube = set()
    for lower, mask in edges:
        axis = mask.bit_length() - 1
        for step in range(3):
            point = [2 * t for t in lower]
            point[axis] += step
            tube.add(tuple(point))
    solid = {(x, y, z) for x, y, z in product(range(13), range(13), range(3))
             if not (5 <= x < 8 and 5 <= y < 8)}
    return tube, solid


def top_cell_example():
    """Assign grades by hand on a padded grid. No DSGRN network is assumed."""
    tube, solid = thickened_pair()

    def grade(x, y, z):
        if x == 13 or y == 13 or z == 3:
            return 3
        point = (x, y, z)
        return 0 if point in tube else 1 if point in solid else 2

    top = [grade(x, y, z) for z in range(4) for y in range(14) for x in range(14)]
    return flow.rook_complex([14, 14, 4], top)


def main():
    solid, loop = winding_pair()
    pair = flow.cubical_cell_pair(3, solid, relative=loop)
    if hasattr(pair, "integral_homology"):
        result = pair.integral_homology()
        print("Integral free ranks", result.betti)
        print("Torsion invariant factors by degree", result.torsion)
        model = top_cell_example().integral_filtration()
        print("Thickened loop, grade 1 torsion", model.interval(1, 1).torsion)
    for prime in (2, 3, 5):
        print(f"F_{prime} relative Betti numbers {pair.betti_numbers(prime)}")


if __name__ == "__main__":
    main()
