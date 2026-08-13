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

The implementation of these selectors is still pending.  They are listed here so
that no later module invents incompatible conventions.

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

Thus, once the additive term is bounded by an explicit constant `A`, choosing
`C >= 5000 A` closes the induction.  The executable certificate checks the exact
cross multiplication, rather than relying on a floating-point decimal.

## Optimized profile

Section 5.4 lists seven changes leading to `K=8+epsilon` and `d>=9`.  Those changes
are currently treated as research tasks, not as constants available for use.
