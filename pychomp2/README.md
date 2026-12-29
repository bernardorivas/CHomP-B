# Ungraded cubical homology in pychomp2 1.1.2

The ungraded cubical matching leaves its critical-cell tables empty. This can crash `MorseComplex` and `Homology`. The full grid has wrapped boundaries and the Betti numbers of a torus. The graded construction excludes the right fringe of a padded grid.

- `generic.patch` routes ungraded matching through `GenericMorseMatching`. Direct calls to `CubicalMorseMatching` still have asymmetric pairs at the fringe.
- `direct.patch` initializes the specialized matching's tables, retains the fringe as critical cells, and prevents asymmetric pairs.

The patches are independent alternatives. To check both on Linux, use Python 3.9 or newer with `pychomp2==1.1.2`, `pybind11`, Python headers, a C++17 compiler and GNU `patch`.

```sh
python -B check_candidates.py
```

The script builds three temporary copies of the bundled sources. It runs 89 homology checks per candidate, including independent ranks over the field with two elements. The direct candidate also checks the matching itself. Both candidates must reproduce the clean build's 336 graded cases exactly. The clean build runs only the graded checks. The installed package stays untouched.
