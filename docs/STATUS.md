# Project status

Last audited: 2026-08-14

## Public claim level

This release is a **certified finite-parameter Gaussian-inverse component**, not
a complete practical `O(n log n)` multiplier.  The central mathematical result
is conventionally proved; the C++ and Arb implementations are finite software
evidence; no result is Lean verified.

| Result | Status | Scope |
|---|---|---|
| Full-operator residual-to-solution enclosure | `PROVED` | Any candidate; exact hypotheses in the theorem package. |
| Sharp omitted-Gaussian tail and explicit bandwidth rule | `PROVED` | One normalized dimension under the stated centered-residue convention. |
| Ordinary band and Woodbury core are strictly row diagonally dominant | `PROVED` | Specific boundary-row split, positive weights, `2w<s`, outward `q<1/2`. |
| Exact no-pivot LU exists for both systems | `PROVED` | Exact arithmetic only. |
| `P=p+O(log s+log p)` guard overhead | `PROVED` in the standard textbook floating-point model | Not an explicit constant for the C++ fixed-point loops. |
| Sparse Arb certificate and adaptive bounded retry driver | `COMPUTATIONALLY VERIFIED` | 22 deterministic tests; 90-case dense-Arb validation. |
| Dependency-free C++ exact-integer residual certificate | `COMPUTATIONALLY VERIFIED` | Honest/adversarial candidates and even-`s` tie convention tested. |
| Cross-language C++/Arb certificate replay | `COMPUTATIONALLY VERIFIED` | 4/4 exact records, 86/86 coefficients, private-table basis probes, and dense full-operator containment. |
| Source-level uniform finite-precision guard coefficient | `CONJECTURED` | Explicit rounding refinement remains open. |
| Composition into the complete relaxed-gap Gaussian map | `OPEN` | Must propagate `D`, permutations, tensor, DFT, and scaling errors. |
| End-to-end recursive `O(n log n)` multiplier | `OPEN` | Prime selection, global error ledger, retry charging, and recurrence closure remain. |

The authoritative result-by-result boundary is
[`CLAIM_LEDGER.md`](CLAIM_LEDGER.md).  The broader inherited multiplier code is
tracked separately by [`proof/obligations.json`](../proof/obligations.json).

## Executable certificate paths

### C++

- `ResidualCertifiedNormalizedInverse` constructs a sparse retained operator.
- Fixed-point banded LU and the rank-`2w` Woodbury correction are untrusted.
- Verification uses exact `2p`-scale products, certified `<2 ULP` entry error,
  a sharp infinite-tail bound, and outward integer division.
- Relaxed Lemma-4.6 acceptance is separated from the stronger published
  Neumann-fallback domain.
- Public Gaussian `A`/`B` methods enforce the closed-unit-disk precondition.
- Exact half-integers follow HvdH's `[x]=floor(x+1/2)` convention; the even-`s`
  regression exists because an adversarial audit found and fixed a ties-down
  defect before release.

### Python/Arb

- Candidate and residual paths store `s(2w+1)` circular-band entries, not a
  dense matrix.
- The adaptive driver has explicit precision, width, attempt, and work caps and
  retains the complete failed-attempt ledger.
- The dense 352-bit Arb checker is separately formulated and intentionally not
  part of the sparse complexity claim.
- Producer and checker share Arb/FLINT as an arithmetic trust dependency.

## Current finite validation record

- C++ release CTest matrix: 6/6 tests.
- Legacy deterministic C++ groups: 27/27.
- Dedicated normalized-inverse C++ groups: 9/9 after the even-`s`, multi-width,
  width-zero, and `SIZE_MAX` hardening.
- Ordinary Python-bigint multiplication oracle: 100 randomized cases plus edge
  cases, up to 2048 bits.
- Actual `--section5-toy` oracle: 50 randomized cases plus edge cases, at most
  144 bits, always `theorem_profile=false`.
- Python certificate tests: 22/22.
- Dense-Arb adversarial validation: 90/90, zero containment or bound failures.
- Cross-language C++/Arb replay: 4/4 exact records and 86/86 retained
  coefficients at 384-bit Arb precision; solution-error units `1, 5, 6,
  16065`.
- Fresh ASan/UBSan bounded matrix on the release tree: both C++ targets, 115
  ordinary-oracle products, 18 Section-5 toy products through 144 bits, and
  the exact-record emitter passed with no diagnostic.  The attempted 62-product
  instrumented toy oracle hit CTest's 1500-second timeout while progressing and
  is explicitly not counted as a pass; the Release build covers all 62.

## Broader inherited implementation

The repository also contains substantial earlier work:

- self-contained arbitrary-precision and fixed-grid arithmetic;
- certified roots and real exponentials;
- synthetic-ring Kronecker multiplication;
- one- and multidimensional synthetic transforms;
- complex convolution and the Bluestein reduction;
- the published truncated-Neumann Gaussian maps;
- reduced coprime transforms and a reduced Proposition-5.4 exact
  reconstruction pipeline; and
- exact checks of the baseline `d=1729` threshold and contraction fraction.

This code is valuable scaffolding, but it does not remove the full-multiplier
blockers printed by `python tools/proof_status.py`.

## Highest-value open obligations

1. Derive an explicit guard-bit coefficient for the actual C++/Arb entry,
   band-LU, core-LU, Woodbury, and residual operations.
2. Integrate the accepted inverse radius into the complete one-dimensional and
   tensor Gaussian-map error ledger under the relaxed gap.
3. Prove setup reuse and bounded retries at a complete recursive level.
4. Instantiate prime selection and all finite Section-5 inequalities for a
   non-toy profile.
5. Close the global recurrence and exact-rounding proof before enabling any
   end-to-end asymptotic claim.
