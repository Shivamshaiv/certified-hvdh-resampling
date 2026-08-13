# Section 2 Fixed-Point Conventions

## Grid and rounding

At precision `p`, `FixedComplex` stores

```text
2^-p (x + i y),    x,y in Z.
```

Every division by a power of two uses signed-magnitude truncation toward zero,
matching the paper's `rho0`.  No machine floating-point value participates in a
correctness decision.

## Lemma 2.1

For half addition/subtraction, the implementation computes the exact signed sums
of scaled coordinates and truncates each by one bit.  Each coordinate error is at
most `1/2` ULP, so the Euclidean error is at most `sqrt(1/2) < 1` ULP.

## Lemma 2.2

The implementation first computes `c u~`.  If it is inside the unit disk, it is
returned exactly.  Otherwise it computes

```text
b = ceil(sqrt(x^2+y^2))
z = 2^p (c u~) / b
rho(z).
```

This follows the paper's projection construction exactly.  The current integer
square root and division are transparent reference algorithms.  Their correctness
is tested, but their cost is not yet reduced to `O(p^(1+delta))`; this is an explicit
open obligation rather than a hidden assumption.

## Lemma 2.4

Complex multiplication computes the four integer coordinate products, combines
them exactly, and truncates by `p` bits.  The result is exactly `rho(uv)`, with error
strictly below `2` ULPs.  The four products pass through `MultiplicationBackend`, so
future recursive dispatch does not require rewriting this layer.
