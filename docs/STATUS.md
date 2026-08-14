# Project status

Last audited: 2026-08-14

## Public claim level

This release contains a **certified finite-parameter relaxed Gaussian path all
the way through a reduced Proposition-5.4 integer multiplication**.  It is not
a practical or asymptotically contracting `O(n log n)` multiplier.  The finite
composition theorem is conventionally proved; the C++ and Arb executions are
finite software evidence; no result is Lean verified.

| Result | Status | Scope |
|---|---|---|
| Full-operator residual-to-solution enclosure | `PROVED` | Any candidate; exact hypotheses in the theorem package. |
| Sharp omitted-Gaussian tail and explicit bandwidth rule | `PROVED` | One normalized dimension under the stated centered-residue convention. |
| Ordinary band and Woodbury core are strictly row diagonally dominant | `PROVED` | Specific boundary-row split, positive weights, `2w<s`, outward `q<1/2`. |
| Exact no-pivot LU exists for both systems | `PROVED` | Exact arithmetic only. |
| `P=p+O(log s+log p)` guard overhead | `PROVED` in the standard textbook floating-point model | Requires a fixed positive margin `q_bar <= 1/2-c`; the hidden constant depends on `c`. Not an explicit constant for the C++ fixed-point loops. |
| Sparse Arb certificate and adaptive bounded retry driver | `COMPUTATIONALLY VERIFIED` | 22 deterministic tests; 90-case dense-Arb validation. |
| Dependency-free C++ exact-integer residual certificate | `COMPUTATIONALLY VERIFIED` | Honest/adversarial candidates and even-`s` tie convention tested. |
| Cross-language C++/Arb certificate replay | `COMPUTATIONALLY VERIFIED` | 4/4 exact records, 86/86 coefficients, private-table basis probes, and dense full-operator containment. |
| Sharp forward Gaussian `A` error | `PROVED` | A row retaining `q` terms has error `<ceil(q(3 alpha+1)/alpha)+1` ULPs; `q<=2 alpha ceil(sqrt(p))` and the exact Lemma-4.5 map-norm cap are checked. |
| Cross-language sharp forward-`A` replay | `COMPUTATIONALLY VERIFIED` | 4/4 axes and 48/48 output rows enclosed by a separately coded 640-bit full-periodic Arb reconstruction; six ingredient mutations rejected. |
| Complete one-dimensional `B` error `<(ceil(U/2)+5)2^-p` | `PROVED` | Accepted residual radius plus exact half, diagonal, product, and permutation ledger. |
| Tensor error recurrence and `d p^2` preservation | `PROVED` | Every axis has an exact norm certificate `L_i<=1`; actual fibres remain in the unit disk. |
| Prepared setup reuse across tensor fibres | `COMPUTATIONALLY VERIFIED` | One factorization per axis; exact setup/per-RHS/reuse counters. |
| Relaxed coprime-DFT/convolution and Proposition-5.4 reconstruction | `COMPUTATIONALLY VERIFIED` | `(5,7)->(8,16)`, `alpha=2`, `p=256`, widths `(2,3)`, exact products through 144 bits. The exact trace passes the Proposition-5.2/5.3 numerical envelopes and `<1/4` reconstruction; only the paper's coarser dimension-absorption diagnostic is false. |
| Guarded finite self-recursive Section-5 witness | `COMPUTATIONALLY VERIFIED` | 800x797-bit root accepts one strict 336x336-bit child; exact C++ and Python bigint oracles pass. All profiles are `theorem_profile=false`. |
| Source-level uniform finite-precision guard coefficient | `CONJECTURED` | Explicit rounding refinement remains open. |
| Uniform success/cost of the complete relaxed map | `CONJECTURED` | Every finite acceptance is sound; a source-level guard/retry theorem is open. |
| End-to-end recursive `O(n log n)` multiplier | `OPEN` | A finite guarded dispatcher now executes one nested level, but prime selection, a uniform parameter family, source-level costs, retry charging, and recurrence closure remain. |

The authoritative result-by-result boundary is
[`CLAIM_LEDGER.md`](CLAIM_LEDGER.md).  The broader inherited multiplier code is
tracked separately by [`proof/obligations.json`](../proof/obligations.json).

## Executable certificate paths

### C++

- `ResidualCertifiedNormalizedInverse` constructs a sparse retained operator.
- Fixed-point banded LU and the rank-`2w` Woodbury correction are untrusted.
- Their parameter-only factors are prepared once and reused for all right-hand
  sides/fibres.
- Verification uses exact `2p`-scale products, certified `<2 ULP` entry error,
  a sharp infinite-tail bound, and outward integer division.
- Relaxed Lemma-4.6 acceptance is separated from the stronger published
  Neumann-fallback domain.
- Public Gaussian `A`/`B` methods enforce the closed-unit-disk precondition.
- The complete residual `B` path checks its half-rounded candidate and exact
  `D0` interval, then reports `ceil(U/2)+5` ULPs and an operator-norm bound.
- Its strip/permutation tape counter does not include residual-solver setup,
  solves, or exact verification; a separate complete-cost flag remains false.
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

- C++ release tests now include a dedicated complete-map/tensor/Section-5 gate.
- Legacy deterministic C++ groups: 27/27.
- Dedicated normalized-inverse C++ groups: 10/10 after the even-`s`, multi-width,
  width-zero, and `SIZE_MAX` hardening.
- Complete residual composition C++ groups: 9/9, including the exact forward
  `A` ledger and the relaxed
  Proposition-5.4 multiplier, forged theorem metadata, and chunk-width
  overflow rejection.
- Ordinary Python-bigint multiplication oracle: 100 randomized cases plus edge
  cases, up to 2048 bits.
- Actual `--section5-toy` oracle: 50 randomized cases plus edge cases, at most
  144 bits, always `theorem_profile=false`.
- Actual `--section5-residual` oracle: relaxed-only inverse parameters, at most
  144 bits, always `theorem_profile=false`.
- Actual `--section5-recursive` oracle: 800x797-bit root, strict 336x336-bit
  accepted child, 28,178,998 backend dispatches, exact Python bigint agreement,
  always `theorem_profile=false`.
- Python certificate tests: 35/35 (22 solver/resampling tests, six complete-`B`
  replay/mutation tests, and seven forward-`A` replay/mutation tests).
- Dense-Arb adversarial validation: 90/90, zero containment or bound failures.
- Cross-language C++/Arb replay: 4/4 exact records and 86/86 retained
  coefficients at 384-bit Arb precision; solution-error units `1, 5, 6,
  16065`.
- Complete-map C++/Arb replay: 5/5 one-dimensional `B` records at 448-bit Arb
  precision, including relaxed-only, strong, width-zero, and even-`s` cases;
  all six ingredient/order mutation regressions are rejected.
- Forward-`A` C++/Arb replay: 4/4 one-dimensional axes and 48/48 target rows
  at 640-bit Arb precision; the exact open-cutoff row counts, `155`/`225` ULP
  ledgers, and dyadic `3/4` norm cap pass, and six mutations are rejected.
- Fresh ASan/UBSan bounded matrix on the release tree: legacy C++ 27/27,
  normalized inverse 10/10, complete residual composition 9/9, finite
  recursive backend 5/5, and all three exact-record emitters passed with no
  diagnostic.  The instrumented bigint oracles passed 115 ordinary products,
  18 Section-5 toy products, and 14 relaxed-residual Section-5 products.  The
  Release CTest separately covers the full 50-case toy and 12-case residual
  randomized samples plus their fixed edges.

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
2. Prove uniform accepted-radius budgets and bounded retries at a complete
   recursive level; finite setup reuse is now executable.
3. Instantiate relaxed-gap prime selection and all finite Section-5 inequalities for a
   non-toy profile.
4. Replace the finite dispatch witness with a role-aware production parameter
   family and prove exact child-size, abandoned-work, and source-cost bounds.
5. Close the optimized global recurrence before enabling any
   end-to-end asymptotic claim.
