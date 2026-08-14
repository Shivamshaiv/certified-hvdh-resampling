# Residual-certified Gaussian composition

Status date: 2026-08-14.

This note records the exact theorem boundary implemented by the residual
Gaussian path.  It is a complete, reduced-parameter Harvey--van der Hoeven
Section-5 computation, but it is **not** an execution of the asymptotically
contracting theorem profile and is **not** yet an unconditional
`O(n log n)` implementation.

## 1. One-dimensional theorem

Let `ulp = 2^-p`, and equip each complex coordinate with its Euclidean norm
and a vector with the maximum coordinate norm.  For the exact normalized
Gaussian matrix

```text
N = I + E,
```

the accepted residual certificate supplies an integer `U` such that

```text
||x_hat - N^-1 z|| <= U ulp.
```

The executable path computes the exact HvdH factorization

```text
B = P_s^-1 D0 (N^-1 / 2) C P_t.
```

`P_t`, `C`, and `P_s^-1` are exact permutations/copies.  Signed half-rounding
contributes less than one complex ULP, so

```text
||rho(x_hat/2) - (N^-1 z)/2||
    < (ceil(U/2) + 1) ulp.
```

For every diagonal entry, the integer-only exponential evaluator returns a
dyadic point with certified error strictly below two ULPs.  The implementation
also checks, rather than assumes, both of the finite postconditions needed to
compose this error:

- every half-rounded inverse candidate is in the closed unit disk;
- the complete interval for every exact `D0` weight lies in `[0,1]`.

A rounded complex product contributes less than two ULPs.  Therefore the
reported complete-map bound is

```text
E_B(U) = ceil(U/2) + 5,
||B_hat(z) - B(z)|| < E_B(U) ulp.
```

This is an a-posteriori theorem.  LU/Woodbury arithmetic is never trusted: a
bad candidate is rejected by the exact full-operator residual, retained-entry
uncertainty, analytic infinite-tail bound, and `q < 1` inverse bound.

## 2. Sharp forward map and tensor composition

For the forward Gaussian map `A=S/2`, let `q_k` be the number of weights
retained in output row `k` and let `q=max_k q_k`.  The implementation uses the
open cutoff from the proof of HvdH Lemma 4.9.  Although that lemma is stated
under all Proposition-4.7 hypotheses, this forward-tail subargument uses only
`alpha>=2`, `alpha^2<p`, and the displayed cutoff.  It gives

```text
m = alpha ceil(sqrt(p)),
q <= 2m.
```

Indeed, with `omega=exp(-pi/alpha^2)`, the omitted tail is strictly below
`omega^(m^2) <= exp(-pi p) < 2^-p`; no inverse-gap hypothesis enters.

Each certified exponential has error `<2` ULPs.  Exact floor division by
`2 alpha` therefore gives a coefficient error

```text
< (alpha+1)/alpha ULPs.
```

A rounded complex product contributes `<2` ULPs, the scaled-integer sum is
exact, and the complete discarded Gaussian tail contributes `<1` ULP.  Thus
the row-uniform bound actually returned by the code is

```text
E_A(q) = ceil(q(3 alpha+1)/alpha)+1,
||A_hat(z)-A(z)|| < E_A(q) 2^-p.
```

The proof of HvdH Lemma 4.5 does not use the stronger Neumann gap.  It supplies
the exact-map norm bound

```text
||A|| < (alpha+1)/(2 alpha),
```

which is stored as an outward `p`-bit dyadic integer.  For the shipped
`p=256`, `alpha=2` profile, `m=32`, `q=64`, the one-axis bound is `225` ULPs,
and the two-axis recurrence gives `394` ULPs rather than the generic
`d p^2 = 131072` allowance.

### Inverse map

The same certificate records an outward dyadic operator-norm bound

```text
L_i >= ||B_i||,
L_i >= Dmax_i / (2 (1-q_i)).
```

Concretely, the implementation stores the outward `p`-bit dyadic

```text
L_i = 2^-p ceil(2^p Dmax_i / (2 (1-q_i))).
```

The finite path requires `L_i <= 1`.  For either forward or inverse axes, if
`R_i` is the accumulated tensor error before an axis and `e_i` is the maximum
accepted local error over all fibres on that axis, the implementation evaluates
the integer recurrence

```text
R_0 = 0,
R_(i+1) = ceil(L_i R_i) + e_i.
```

All layout permutations are exact.  The actual fixed tensor is scanned after
every axis by the one-dimensional API, and the final tensor is scanned again.
The residual path is accepted only when

```text
R_d <= d p^2,
```

so it preserves the published tensor envelope used downstream.

The band LU, boundary solves, corner correction, and dense Woodbury core are
prepared once per axis.  All fibres reuse those factors.  Exact counters expose
one setup, the per-right-hand-side work, cumulative solve work, and reuse.

## 3. Downstream Section-5 path

The residual option is threaded through the executable operator stages used by:

1. the Proposition 5.2 normalized coprime DFT construction;
2. the Proposition 5.3 normalized tensor convolution construction;
3. Proposition 5.4 splitting, Agarwal--Cooley layout, recovery, and exact
   rounding.

The executable relaxed profile is:

| parameter | value |
|---|---:|
| source shape | `(5, 7)` |
| target shape | `(8, 16)` |
| `S`, `T`, ring dimension | `35`, `128`, `16` |
| `alpha`, `p`, chunk bits | `2`, `256`, `8` |
| circular half-widths | `(2, 3)` |
| maximum operand size | `144` bits |
| `theorem_profile` | `false` |

Both axes satisfy the relaxed Lemma-4.6 condition:

```text
4(8-5) >= 5,
4(16-7) >= 7.
```

Both deliberately fail the published Proposition-4.7 Neumann condition:

```text
16(8-5)  = 48  <= 256*5,
16(16-7) = 144 <= 256*7.
```

Thus a successful execution cannot silently be the old Neumann branch.  With
at most 18 chunks, the ordinary product has degree at most `34 < S=35`, so
there is no cyclic wrap.  The computed convolution error is inserted into the
exact quarter-ULP reconstruction inequality before any coefficient is rounded.

The tiny executable profile fails the paper's coarse dimension-absorption
sufficient inequality.  This is a negative regression, not a hidden ignored
boolean.  The sharper finite ledger nevertheless passes the actual numerical
envelopes that occur in Propositions 5.2 and 5.3.  For `d=2`, `p=256`,
`T=128`, and `gamma=16`, the exact witness records:

| quantity | exact strict ULP bound | paper envelope |
|---|---:|---:|
| each forward `A` tensor | `394` | `131072` (`d p^2`) |
| first/second forward Proposition-5.2 call | `79167491` | `1879048192` |
| inverse Proposition-5.2 call | `79036419` | `1879048192` |
| Proposition-5.3 convolution | `16615998213` | `1924145348608` |

The returned integer additionally requires and passes the strictly smaller
instance-specific reconstruction condition:

```text
4 * recovery_scale * actual_composed_error_units < 2^p.
```

Consequently this is a faithful finite operator/reconstruction witness that
meets the displayed Proposition-5.2/5.3 numerical bounds without satisfying
the proof's convenient dimension-absorption shortcut.  It is still not the
asymptotically contracting theorem profile.

Run the complete path with:

```console
pnm_mul --section5-residual d5b1a9c77f 8c02e59b73
```

The CLI prints `theorem_profile=false` and rejects operands above 144 bits.

## 4. Claim boundary

`PROVED` here means the conventional finite error inequalities above, with
their assumptions checked by executable integer certificates.
`COMPUTATIONALLY VERIFIED` means the listed finite profiles/tests ran and were
cross-checked.  No result in this note proves:

- uniform success or a uniform bit cost for the untrusted LU candidate;
- a source-level deterministic multitape guard-bit bound;
- a prime/parameter generator closing the optimized Section-5 recurrence;
- a uniform theorem-profile recursive parameter family and production backend;
- practical or asymptotically contracting multiplication at workstation sizes.

The public multiplication entry point also rejects every caller-supplied
`theorem_profile=true` record.  That bit remains reserved until an authenticated
source-refined theorem-profile constructor exists.

The fresh dated search found an earlier public HvdH implementation attempt,
so this project does not claim to be the first HvdH code.  No earlier public
artifact was located that combines the exact normalized operator, a reusable
circular-band/Woodbury candidate, a full infinite-tail residual certificate,
complete `B`/tensor error propagation, and an end-to-end relaxed Proposition-5.4
execution.  This is a search-qualified novelty statement, not proof of global
priority.
