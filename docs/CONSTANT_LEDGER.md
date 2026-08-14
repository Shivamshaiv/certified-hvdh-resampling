# Baseline Constant Ledger

This document records the conservative constants used in the fully detailed
unconditional argument.  “Implemented” means the value is generated or checked by
code; it does not mean the entire surrounding lemma is complete.

## Global choices

| Symbol | Value | Source | Status |
|---|---:|---|---|
| `d` | `1729` | proof of Theorem 1.1 | implemented |
| `n0` | `2^(d^12)` | start of Section 5 | exponent implemented |
| `log2(n0)` | `713739807325663489766475852620783120641` | exact `1729^12` | implemented |
| recurrence numerator `K` | `1728` | Corollary 5.5 | implemented |
| normalized factor | `1728/(d-1/2)=3456/3457` | Corollary 5.5 | implemented |
| convenient upper bound | `4999/5000 = 0.9998` | proof of Theorem 1.1 | exact comparison implemented |

## Parameters for an `n`-bit multiplication

For `n >= n0`, the paper chooses

```text
b     = ceil(log2 n)
p     = 6 b
alpha = ceil((12 d^2 b)^(1/4))
gamma = 2 d alpha^2
4n/b <= T < 8n/b, where T is a power of two
T^(1/d) <= r < 2 T^(1/d), where r is a power of two
```

Then `T=t1...td`, with each `ti` equal to `r` or `r/2`.  Prime sizes satisfy

```text
eta = 1/(4d)
(1-2eta) ti < si <= (1-eta) ti
S = s1...sd
1/2 < S/T < 1.
```

The baseline host-representable selectors and their integer inequalities are
implemented in `section5_parameters.cpp`.  A uniform theorem-scale prime
selection/cost refinement remains pending.

## Numerical bounds to instantiate

The following published bounds must become generated certificates:

```text
Theorem 3.1 transform error       < 8 T log2 T
Theorem 3.1 recursive cost        < (4T/r) M(3rp) + lower-order work
Theorem 4.1 resampling errors     < d p^2 for each of A and B
Proposition 5.2 transform error   < 2^(gamma+5) T log2 T
Proposition 5.3 convolution error < 2^(gamma+8) T^2 log2 T
Proposition 5.4 recurrence        < (12T/r) M(3rp) + O(n log n)
```

The phrase `O(n log n)` in the last line is the central constant-extraction task.
Every contribution will receive a name and an integer coefficient before the final
claim is enabled.

## Why `d=1729`

Corollary 5.5 yields

```text
T(n) < [1728/(d-1/2)] T(3rp) + O(1).
```

At `d=1729`, the exact coefficient is

```text
3456/3457 = 0.999710... < 4999/5000.
```

Thus, once the additive term is bounded by an explicit constant `A`, the
paper's rounded choice `C >= 5000 A` closes the induction.  Retaining the exact
coefficient gives the strictly tighter condition

```text
C >= 3457 A,
```

because `1/(1-3456/3457)=3457`.  Neither statement removes the independent
base-case constant `B`.  All comparisons are exact cross multiplications.

## Supplied conditional additive ledger

The user supplied a report, but not its named commit/bundle, claiming the
conditional macro constant

```text
A = 2053 * 2^4096 < 2^4108.
```

Its arithmetic and the tighter `3457 A` induction closure are independently
checked by `tools/verify_external_explicit_a.py`.  The underlying `PNM-TM-v1`
primitive caps, source refinement, and 16 open blockers cannot be checked
without the absent source.  See
[`EXTERNAL_EXPLICIT_A_AUDIT.md`](EXTERNAL_EXPLICIT_A_AUDIT.md).

## Optimized profile

Section 5.4 lists seven changes leading to `K=8+epsilon` and `d>=9`.  Those changes
are currently treated as research tasks, not as constants available for use.

The finite `(5,7)->(8,16)`, `alpha=2` residual profile exercises the complete
relaxed computation, but its dimension and child work do not contract.  It is
therefore evidence for the composition edge, not an optimized recurrence
constant.
