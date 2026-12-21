# Exact product grid
Standard-library Python 3.8+ utilities for exact orthant sums on a rectangular
product grid and weighted upper-tail selection. Values are integers or
`fractions.Fraction` objects. Floats are rejected rather than rounded.

```python
from fractions import Fraction
from product_grid import orthant_zeta, upper_tail

# Row-major 2-by-2 table. Sum above-in-index on axis 0, below on axis 1.
assert orthant_zeta((2, 2), [1, 2, 3, 4], reverse_axes=(0,)) == [4, 10, 3, 7]

tail = upper_tail([(5, 1), (3, 1), (3, 2), (0, 4)], Fraction(3, 2))
assert tail.score_integral == Fraction(13, 2)
assert tail.cutoff == 3
assert tail.cutoff_group_mass == 3
assert tail.cutoff_group_take == Fraction(1, 6)
```

## Interface and exactness
- `orthant_zeta(shape, values, reverse_axes=())` returns a new flat list
  in row-major order. Axis lengths must be positive integers, and an empty
  shape represents a singleton zero-dimensional grid. At output index
  `t`, the input index `i` contributes when `i[a] <= t[a]` along every
  forward axis and `i[a] >= t[a]` along every specified reversed axis.
  The implementation scans mixed-radix lines one axis at a time: after
  processing a line, its entries are inclusive one-dimensional sums.
  Applying this operation along each axis yields the rectangular orthant
  by the distributive law, including mixed forward/reverse directions.
  For (n) grid cells and (d) axes, uses at most (dn) exact additions
  and (O(n+d)) storage. Numeric bit cost depends on the inputs.
- `upper_tail(entries, requested_mass)` accepts `(score, available_mass)`
  pairs and returns the exact weighted score integral, cutoff group mass,
  and selected fraction of that group. Masses must be nonnegative; scores
  may be negative. For a positive request, all strictly higher-score groups
  are fully selected, every cutoff member is selected in the reported
  fraction, and lower scores are skipped. Swapping equal masses from a
  selected lower-score entry to any unselected higher-score entry cannot
  reduce the integral, proving this policy optimal for divisible,
  unconstrained mass. Zero requested mass has no cutoff. A request larger
  than the available mass raises `ValueError`. Grouping and sorting take
  (O(n+glog g)) expected operations for (g) distinct positive-mass scores.

## Tests
`python -B -m unittest -v` compares 2,916 exhaustive orthant cases and
300 seeded rational grids against direct enumeration, 1,600 weighted tail
cases against an independent expanded-microtoken oracle, and checks a
224,000-cell scaling example. Includes exact tie and invalid input tests.
