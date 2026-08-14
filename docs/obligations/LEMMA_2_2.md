# Lemma 2.2: scaling and projection

`FixedComplex::scale_and_project` now contains no variable-size invocation of the
reference binary divider or restoring square root.  It performs the paper's
operation

```text
rho(c u)                       when ||c u|| <= 1,
rho(2^p c u / ceil(||c u||))   otherwise,
```

with exact signed integers.  Every variable-size product is made through the
`MultiplicationBackend` boundary.

## Division certificate

`div_mod_newton` starts with a 60-bit upper truncation of the divisor and hence a
lower dyadic reciprocal.  It doubles the fractional precision using

```text
x <- x (2 - D x)
```

at each step, then forms a quotient estimate with four guard bits.  Exact final
correction produces `q,r` and the executable certificate checks

```text
N = qD + r,    0 <= r < D,    corrections <= 4.
```

There are at most `ceil(log2(n+4))` reciprocal refinements.  The implementation
therefore costs a logarithmic number of backend multiplications on at most
`O(n)`-bit operands plus linear scans.  This conservative bound is sufficient
for the `p^(1+delta)` lower-order term used in the paper.

## Square-root certificate

`sqrt_floor_newton` starts at the power-of-two upper bound and applies

```text
x <- floor((x + floor(N/x))/2)
```

until it stops decreasing.  It checks

```text
x^2 <= N < (x+1)^2
```

with backend products and records the exact number of Newton steps and final
corrections.  The step count is bounded by
`2 + ceil(log2(bit_length(N)+1))`, up to the two explicitly allowed terminal
steps.  `sqrt_ceil_newton` adds one exactly when the floor root is not exact.

Consequently the projection branch uses at most a logarithmic number of exact
Newton divisions, hence a conservative `O(M(p) log^2 p + p log^2 p)` bit-cost
bound.  For every fixed `delta > 0`, this is `O(p^(1+delta))` under the theorem's
recursive multiplication hypothesis and is lower order in the Section 5
recurrence.
