# Lemma 3.2: Synthetic FFT over `R = C[y]/(y^r + 1)`

## Scope

This obligation covers the one-dimensional normalized synthetic transform

```text
G_t : R^t -> R^t,
(G_t u)_j = (1/t) sum_{k=0}^{t-1} y^(-2rjk/t) u_k,
```

where `r >= 2` is a power of two and `t` is a power-of-two divisor of `2r`.
The adjoint-sign transform `G_t*` is obtained by reversing the signs of the
exponents.  The implementation is

```text
synthetic_fft_normalized(input, inverse, counters, trace)
```

in [`src/synthetic_fft.cpp`](../../src/synthetic_fft.cpp).

The current status is:

- functional refinement: implemented and tested;
- paper error bound `epsilon <= log2(t)`: represented by an exact integer
  certificate and tested against a direct exact oracle;
- asymptotic operation structure `O(trp log t)`: implemented and counted;
- absolute bit-operation coefficients for the repository's Turing refinement:
  still pending.

## Representation and preconditions

Each element of `R~_o` is represented by `r` `FixedComplex` coefficients at one
common precision `p`.  The mathematical preconditions are:

1. `r` is a positive power of two with `r >= 2`;
2. `t` is a positive power of two and `t | 2r`;
3. every complex coefficient of every input ring element lies in the closed unit
   disc.

The implementation checks the shape and divisibility conditions.  The unit-ball
condition is a mathematical precondition carried by the caller; test vectors check
it independently.  Higher-level certified types may make this condition structural
later.

## Radix-two identity

Write `t = 2h`.  Pair the terms with indices `k` and `k+h`.  Since `y^r = -1`,

```text
y^(-2rj(k+h)/t) = y^(-2rjk/t) (-1)^j.
```

Define, for `0 <= k < h`,

```text
v_k = (u_k + u_(k+h)) / 2,
w_k = y^(-2rk/t) (u_k - u_(k+h)) / 2.
```

Then

```text
(G_t u)_(2 ell)     = (G_h v)_ell,
(G_t u)_(2 ell + 1) = (G_h w)_ell.
```

For `G_t*`, the same derivation uses `y^(+2rk/t)` in the second branch.  The code
forms the two rounded half-butterfly values, applies the appropriate exact `y`
power to the difference branch, recursively transforms the two halves, and
interleaves them.

## Exact twiddle action

Multiplication by `y^q` does not invoke complex or integer multiplication.  For

```text
a(y) = sum_{i=0}^{r-1} a_i y^i
```

and `q` reduced modulo `2r`, each source coefficient moves to

```text
target = (i + q) mod 2r.
```

If `target >= r`, the target is reduced by `r` and the coefficient is negated,
because `y^(target) = -y^(target-r)`.  Thus the twiddle is an exact signed
permutation, preserves the supremum norm, and introduces zero numerical error.
This is implemented by `multiply_by_y_power`.

## Numerical error recurrence

Each coordinatewise half-addition or half-subtraction is the Lemma 2.1 operation
and incurs error strictly below one ULP.  Consequently the ring values `v~` and
`w~` each approximate their exact targets with error below one ULP in the
coefficient supremum norm.  The twiddle permutation is exact.

Let `E(t)` be the worst-case transform error in ULP units.  The normalized
synthetic transform has operator norm at most one.  Composition with either
recursive branch therefore gives

```text
E(1) = 0,
E(t) <= E(t/2) + 1.
```

Induction yields

```text
E(t) <= log2(t).
```

`SyntheticFftTrace::error_bound` stores this integer bound without floating point.
The randomized test constructs the exact transform numerator using only signed
coefficient permutations and verifies, for every output coefficient,

```text
| t * output_scaled - exact_numerator | <= t * log2(t)
```

in the complex Euclidean norm.

## Exact structural counts

Let `L = log2(t)`.  At every recursion level, the subproblem lengths sum to `t`.
The executable trace therefore certifies the following identities:

```text
radix-two stages                 = L
butterflies                      = (t/2) L
ring half-add/sub operations     = t L
complex-coordinate half rounds  = t r L
twiddle rotations               = (t/2) L
twiddle coefficient moves       = (t r/2) L
interleaved ring-element moves   = t L
asymptotically large products    = 0
```

The deterministic tests assert each identity for every power-of-two `t <= 2r` for
`r = 4` and `r = 8`, in both transform directions.

## Bit-cost consequence and remaining constant

For unit-ball inputs, each scaled real or imaginary coordinate has at most `p+1`
bits including sign.  A half butterfly performs a constant number of signed
`O(p)`-bit additions/subtractions and one-bit truncations.  A twiddle performs
`r` signed coordinate copies, and interleaving moves ring objects whose total
payload is `O(rp)` bits.  Combining these costs with the exact event counts gives

```text
C(G~_t) <= A_half * t r p log2(t)
          + A_twiddle * t r p log2(t)
          + A_layout * t r p log2(t)
          + A_base * r p,
```

for architecture-independent constants determined by the eventual multitape
encoding.  Hence the implemented structure has the paper's
`O(trp log t)` form.

This obligation remains complexity-`partial` until `A_half`, `A_twiddle`,
`A_layout`, and allocation/copy constants are instantiated in the repository's
formal bit-machine vocabulary.  No recursive multiplication term is hidden here.

## Tests and negative cases

The C++ suite checks:

- agreement with a direct exact transform oracle for forward and adjoint signs;
- the `log2(t)` error certificate;
- all exact structural counts above;
- preservation of the coefficient unit-disc invariant on small inputs;
- rejection of empty, non-power-of-two, incompatible-shape, invalid-ring, and
  oversized/non-divisor transform requests.

Tests are bug detectors, not substitutes for the induction argument above.
