# Adversarial audit of the C++ normalized-inverse certificate

Date: 2026-08-14

Scope: `include/pnm/normalized_inverse.hpp`,
`src/normalized_inverse.cpp`, the centered-residue plan shared with
`src/gaussian_resampling.cpp`, and
`tests/test_certified_normalized_inverse.cpp`.

This local component audit has been updated for the v0.3 prepared-solver
refactor.  Separate documents and replay gates cover the later complete `B`,
tensor, and reduced Section-5 composition; they are not silently imported into
the normalized-inverse proof below.

This is a source audit of the finite C++ component, not a formal program proof.
The multiplication backend and `CertifiedRealExponential`'s already documented
integer interval contract are trusted dependencies.  No claim about the full
Harvey--van der Hoeven multiplier follows from this audit.

## Verdict

After repairing one material operator-definition defect found during this
audit, no remaining false-acceptance path was found in the normalized inverse
certificate.  The residual inequality, dyadic scales, Gaussian tail, circular
band split, Woodbury orientation, and relaxed-versus-published fallback split
are internally consistent.

The result is therefore a conditional `COMPUTATIONALLY VERIFIED` finite
artifact, subject to the trusted dependencies and limitations below.  It is not
`LEAN VERIFIED`, and it is not a source-level proof of a uniform guard-bit
constant or an end-to-end `O(n log n)` multiplier.

The public-API termination overflow found during the audit was also repaired,
and focused coverage now includes rank-four, rank-six, and zero-width
Woodbury cases.  A separate 384-bit Arb program now replays exact C++ records
for all four covered widths.  Remaining gaps are certificate-field mutation
replay and uniform source-level proof obligations; neither is evidence of a
known false acceptance.

## Material defect found and repaired: half-integer convention

The primary paper defines

```text
[x] = floor(x + 1/2),
```

so exact half-integers round upward and the centered residue lies in
`[-1/2, 1/2)`.  The initial C++ implementation instead selected the upper
quotient only when `remainder > source - remainder`; equality therefore rounded
down.  This occurs for even `s`, odd coprime `t`, and index `s/2`.

This was not a cosmetic representation difference.  It made the C++
certificate target a different normalized matrix from the matrix in HvdH
Section 4.  An independent Arb reproduction at

```text
s=8, t=9, alpha=3, w=3, RHS=e_3
```

gave ties-up and ties-down candidates differing by approximately
`8.514383428051581e-4`, although each self-consistent residual calculation
reported an error near `1e-47`.  Consequently a residual test that rebuilt only
the same wrong matrix could not expose the defect.

The repair is present in both matrix-construction paths:

- `src/normalized_inverse.cpp`: the centered-remainder comparison is now
  `remainder >= complement`;
- `src/gaussian_resampling.cpp`: the shared resampler plan likewise uses
  `remainder >= source - remainder`.

The focused regression `test_even_source_uses_paper_ties_up_convention` now:

1. checks that `s=8`, `t=9`, `ell=4` selects quotient `5` and centered numerator
   `-4`; and
2. independently rebuilds retained ties-up coefficients and checks the exact
   scale-`2^(2p)` residual of a basis candidate.

This regression would fail against the pre-repair code: in the chosen basis
column the largest ties-up retained coefficient is about `3.24e-22`, whereas
the erroneous ties-down row contributes about `8.51e-4`.

Primary-source check: Harvey and van der Hoeven, *Integer multiplication in time
O(n log n)*, Section 4, explicitly say that ties round upward.  Official article
record: <https://annals.math.princeton.edu/2021/193-2/p04>.

## Certificate equation and scale audit

Write the exact infinite normalized operator as

```text
N = I + E,
```

the retained exact circular band as `N_w`, and its stored dyadic approximation
as `N_hat`.  The implementation proves

```text
||x_hat - N^-1 y||_(infinity, coordinate-L1)
  <= (r_hat + delta * ||x_hat||) / (1 - q),
```

where

```text
r_hat = ||y - N_hat x_hat||,
delta >= ||N - N_hat||,
q >= ||E||,
q < 1.
```

The use of `|Re z| + |Im z|` is conservative for the paper's complex modulus:
`|z| <= |Re z| + |Im z|`.  Since every Gaussian matrix coefficient is a
nonnegative real scalar, the row-sum operator estimate is valid for this
coordinate norm.

The exact integer scales are consistent:

| C++ field or quantity | Integer scale | Audit result |
|---|---:|---|
| retained coefficients, row sum, coefficient uncertainty, omitted tail, `q` | `2^-p` | Correct |
| RHS and candidate coordinates | `2^-p` | Correct |
| exact residual against `N_hat` | `2^(-2p)` | Correct |
| `delta * ||x_hat||` | `2^(-2p)` | Correct |
| final solution radius | `2^-p` | Correct |

In particular, `verify_candidate` shifts `y` and the diagonal candidate by `p`
bits and subtracts exact products of two scale-`2^-p` integers.  It then adds

```text
matrix_error_units * candidate_norm_units
```

at the same `2^(-2p)` scale.  Finally,

```text
ceil(full_residual_units / (2^p - q_upper_units))
```

has scale `2^-p`, exactly as recorded in `solution_error_units`.  There is no
missing factor of `2^p` in this division.

Candidate arithmetic is not used as a proof premise.  Fixed-point LU may round,
encounter a zero pivot, or return a poor vector; acceptance depends only on the
subsequent exact-integer residual and radius comparison.

## Gaussian coefficient and tail audit

For row `ell` and retained nonzero displacement `h`, the C++ integers represent

```text
s * beta_ell
s * (t*h/s + beta_ell)
```

and construct the exact exponent numerator

```text
alpha^2 * ((t*h + s*beta_ell)^2 - (s*beta_(ell+h))^2)
```

over denominator `s^2`.  The column is `(ell+h) mod s`.  This matches the
published normalized coefficient after the ties-up repair.

There are exactly `2w` retained off-diagonal exponentials per row under
`2w < s`.  Each certified exponential has error strictly below two output
ULPs, so `4w` output ULPs is a safe non-strict row bound for retained-entry
uncertainty.

The omitted-tail code implements

```text
2 * exp(pi*alpha^2/4
        - pi*alpha^2*(t/s)^2*(w+1/2)^2)
  / (1 - exp(-pi*alpha^2*(t/s)^2*(2w+1))).
```

The first exponent is encoded as

```text
-pi * alpha^2 * (t^2*(2w+1)^2 - s^2) / (4*s^2),
```

and the geometric ratio as

```text
exp(-pi * alpha^2 * t^2*(2w+1) / s^2).
```

Adding two ULPs to each independently certified exponential, using the smaller
outward denominator `1-ratio_upper`, multiplying the numerator by two, and
applying exact ceiling division is directionally correct.  Positivity of the
Gaussian entries makes a displacement-sum tail safe even when omitted
displacements collide modulo `s`.

The same two uncertainties are used in the right places:

```text
matrix_error = retained_entry_error + omitted_tail
q_upper      = max_stored_retained_row_sum + matrix_error.
```

Thus `q_upper` bounds the full infinite `||E||`, while `matrix_error` bounds
`||N-N_hat||`.  Reusing the retained-entry term in both statements is necessary,
not double-counting inside either one.

## Circular band, LU, and Woodbury audit

The domain condition `band_width <= (source-1)/2` is equivalent to `2w < s`.
It prevents retained displacement collisions and makes the ordinary/wrap split
unambiguous.

The ordinary band LU loops have the standard bounds:

- pivot rows extend through `min(k+w,s-1)`;
- update columns extend through `min(k+w,s-1)`;
- forward and backward solves read only the stored lower and upper bandwidths.

No out-of-band `at()` access was found for a valid domain point.

For the corner correction, the boundary rows are

```text
0,...,w-1,s-w,...,s-1.
```

Let `U` contain their coordinate columns and let each stored correction row be
a row of `V^T`.  The implementation forms

```text
Z = B^-1 U,
H = I + V^T Z,
base = B^-1 y,
x_hat = base - Z H^-1 V^T base,
```

which is the correctly oriented Woodbury formula for `B + U V^T`.  Real and
imaginary coordinates may be solved separately because the Gaussian matrix is
real.

The LU and dense-core calculations are intentionally untrusted.  Their no-pivot
structure affects candidate quality and cost, not certificate soundness.

## Domain and fallback semantics

The relaxed certificate domain checks, using exact integers:

- `p > 100`, `2 <= s < t < 2^p`;
- `alpha >= 2` and `gcd(s,t)=1`;
- `alpha^2*(t-s) >= s`;
- `2w < s`.

The published Neumann domain additionally checks

```text
alpha^2 < p,
alpha^4*(t-s) > p*s.
```

An LU/Woodbury candidate may be residual-certified on the relaxed domain.  If
it misses the radius there, `solve` returns the rejected certificate and does
not silently label a Neumann fallback as available.  The Neumann fallback is
attempted only on the stronger published domain.  Every partial Neumann sum is
again accepted only through the same residual theorem.

## Termination defect found and repaired: maximum cap wrap

The Neumann loop has the form

```cpp
for (std::size_t term_index = 1U;
     term_index <= maximum_neumann_terms;
     ++term_index) {
    // ...
}
```

In the initially audited version, a caller could supply
`maximum_neumann_terms == SIZE_MAX`; if no earlier candidate was accepted,
incrementing the last index wrapped to zero and the loop did not terminate.
This was a genuine unsigned-control-flow bug, although reaching the wrap would
have required an infeasible number of iterations.  It could not produce a
false certificate.

The fixed implementation rejects `SIZE_MAX` before entering the loop and the
focused suite checks that boundary.  Since every other admitted maximum is at
most `SIZE_MAX-1`, the final increment reaches at most `SIZE_MAX` and the next
comparison terminates without wraparound.

Arithmetic-operation counters can also wrap at extreme workloads.  They are
diagnostics only and do not enter any acceptance inequality; a complexity trace
requiring exact counts should nevertheless use checked addition.

## Test adequacy

Executed in a WSL2 GNU 11.4.0 Debug build with AddressSanitizer and
UndefinedBehaviorSanitizer enabled:

```text
certified normalized inverse: 10/10 test groups passed
legacy C++ suite: 27/27 test groups passed
```

No sanitizer finding occurred in those runs.

The focused suite now covers input-domain rejection, the repaired even-`s`
convention, honest and forged candidates, relaxed-domain fallback labeling,
two-term Neumann rejection, the `SIZE_MAX` cap boundary, 24 deterministic
complex right-hand sides, accepted rank-four and rank-six Woodbury solves, and
the zero-width identity-band case.

Cross-language hardening completed for this release:

1. `pnm_certificate_replay` emits four exact records spanning `w=0,1,2,3`,
   ranks zero through six, and the even-`s` ties-up case.  It basis-probes every
   private coefficient-table column before emission.  The separately coded
   384-bit Arb consumer checked 4/4 records, all 86 coefficients, all integer
   identities, the infinite tail, the full `q` bound, and dense-solution
   containment.

Coverage still needing improvement:

1. Mutate each serialized certificate ingredient independently in a replay checker:
   retained coefficient, tail upper endpoint, `q`, residual, candidate norm,
   and radius denominator.

## Nonclaim limitations, not correctness defects

- This certificate object covers only the normalized one-dimensional inverse.
  The separate complete-map theorem, C++ trace, and 448-bit Arb replay certify
  the finite `D`, `C`, permutation and tensor composition; the reduced
  Section-5 path separately checks its exact DFT/scaling/reconstruction ledger.
  None of those finite gates is a uniform source-level theorem.
- The live record is not cryptographically authenticated and its public fields
  are mutable.  This audit concerns a record returned directly by the checked
  call, not hostile post-return serialization.
- A custom faulty `MultiplicationBackend`, allocator failure, data race on a
  shared counter/backend, or a defect in the certified exponential dependency
  is outside this local proof boundary.
- The ordinary-band factorization, boundary solves, and Woodbury core are
  prepared once per normalized-inverse object and reused across right-hand
  sides.  Exact setup/per-RHS/reuse counters are regression-tested.  Uniform
  amortization over a complete asymptotic recursive level remains open.
- Operation counts are scalar-operation diagnostics, not a measured or proved
  bit-complexity theorem.

## Release disposition

The pre-repair ties-down build was a `NO-GO`: it could certify the inverse of
the wrong matrix for even `s`.  The repaired build is a conditional `GO` for
the narrowly stated finite normalized-inverse artifact: the `SIZE_MAX`
termination edge is closed and the Woodbury-width tests now cover ranks zero,
two, four, and six.  It remains a `NO-GO` for claims of a complete executable
Harvey--van der Hoeven multiplier or a proved end-to-end `O(n log n)` branch.
