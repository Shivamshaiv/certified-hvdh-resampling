# Certified Gaussian inverse proof map

Last audited: 2026-08-14

This map covers only the residual-certified inverse of the normalized
one-dimensional Gaussian system. The proof text is
[`paper/certified_gaussian_inverse.tex`](../paper/certified_gaussian_inverse.tex),
and claim statuses are authoritative in
[`docs/CLAIM_LEDGER.md`](CLAIM_LEDGER.md).

## 1. Dependency graph

```text
HvdH Section 4.2 definitions
  beta_l, N = I + E, positive Gaussian weights
                    |
                    +-----------------------------+
                    |                             |
HvdH Lemma 4.6: ||E|| < q < 1/2       centered-residue inequality
                    |                             |
          ||N^-1|| <= 1/(1-q)            sharp tail delta_w
                    |                             |
                    +---------------+-------------+
                                    |
                     residual-to-solution enclosure
                                    |
             +----------------------+----------------------+
             |                                             |
    finite acceptance record                    2w < s circular band
                                                           |
                                              B + U V^T decomposition
                                                           |
                                  B/H conditioning and exact Woodbury formula
                                                           |
                                 setup/RHS/storage arithmetic-operation theorem
                                                           |
                   Higham DD growth theorem ---- model-level guard-bit corollary
                                                           |
                                              source-level refinement OPEN

complete independently proved HvdH level + capped attempt
                                    |
                    theorem-preserving whole-level fallback
```

No arrow in this graph reaches an end-to-end Section 5 recurrence. That edge is
deliberately absent.

## 2. Conventional theorem inventory

| Proof item | Result | Depends on | Does not depend on |
|---|---|---|---|
| Hypothesis 2.1 | Exact local domain: `s<t`, coprime, `theta>0`, `alpha^2 theta>=1`; optional literal Proposition 4.7 restrictions are listed separately. | Integer/rational comparisons. | LU, floating point, experiments. |
| Proposition 2.2 | `N` invertible and `||N^-1|| <= 1/(1-q_bar)`. | HvdH Lemma 4.6 and an outward `q_bar`. | Tail truncation or candidate quality. |
| Lemma 3.1 | Sharp pointwise displacement lower bound. | Only `|beta_l|<=1/2` and `t/s>1`. | HvdH's weakened theta-only estimate. |
| Theorem 3.2 | Explicit `delta_w^sharp >= ||E-E_w||_inf`. | Lemma 3.1, positivity, geometric series. | `2w<s`; the analytic bound remains valid after coordinate collisions. |
| Corollary 3.3 | Explicit sufficient inequality for a `2^-P` tail and `w=O(1+sqrt(P)/alpha)`. | Theorem 3.2, `alpha>=2`, `w>=1`. | LU stability. |
| Theorem 4.1 | A-posteriori residual enclosure with RHS and matrix uncertainty. | Proposition 2.2, induced-norm triangle inequality. | Any assumption that LU/QR is stable. |
| Proposition 5.1 | Boundary-row Woodbury factorization; bounds for `B^-1`, `K`, and `H^-1`; strict row diagonal dominance; exact no-pivot LU existence. | `2w<s`, positive weights, `q_bar<1/2`, the specific boundary-row injection. | An arbitrary low-rank factorization or midpoint numerics. |
| Theorem 6.1 | `O(sw^2+w^3)` setup, `O(sw+w^2)` per RHS, `O(sw+w^2)` storage. | Sparse ordinary band, rank `2w` corners. | Dense allocation or dense residual scans. |
| Model-level stability remark | `P=p+O(log s+log p)` in the standard textbook floating model. | Proposition 5.1; Higham Theorems 9.3, 9.4, 9.9 and equation (9.17). | A concrete C++ fixed-point guard-bit coefficient. |
| Proposition 7.2 | A capped failed attempt followed by whole-level restart preserves the published asymptotic bound. | Independent complete fallback, proved cap, and a composition theorem for every accepted local radius. | Reusing relaxed parameters in the published Neumann loop. |

## 3. External dependencies and their exact use

### Harvey--van der Hoeven (published)

Primary source: [Annals 193 (2021), 563--617](https://doi.org/10.4007/annals.2021.193.2.4).

| Source item | Imported statement | Use here |
|---|---|---|
| Section 4.2 | Definitions of `beta_l`, `T'`, `D`, `N=T'D=I+E`, and the exact Gaussian coefficients. | Defines the system being certified. |
| Theorem 4.2 / equation (4.2) | Resampling identity and `D N^-1 C` as the selected-system left inverse. | Explains how the local inverse is consumed; not reproved as a complete resampling theorem. |
| Lemma 4.6 | `||E|| < 2.01 exp(-pi alpha^2 theta/2) < 2^(-alpha^2 theta)`. | Sole external analytic premise for invertibility and residual amplification. |
| Proposition 4.7 | Published finite restrictions and complete Neumann-based one-dimensional map. | Defines the independent fallback target and composition obligations. |
| Section 4.4.2 | Suggested LU preprocessing and relaxed `theta >= 1/alpha^2` regime. | Motivation only; it supplies no error theorem used as a premise. |

### Higham/Wilkinson (published numerical analysis)

Primary reference used by this package: Nicholas J. Higham,
[*Accuracy and Stability of Numerical Algorithms*, 2nd ed.](https://doi.org/10.1137/1.9780898718027),
Sections 9.3, 9.5, and 9.7.

- Theorem 9.9 (attributed there to Wilkinson): Gaussian elimination without
  pivoting exists for nonsingular row- or column-diagonally-dominant matrices
  and has growth factor at most two.
- Theorems 9.3--9.4: standard componentwise backward-error bounds for LU and
  the computed solution.
- Equation (9.17): a polynomial norm bound on `|L||U|` for row-diagonally-
  dominant matrices, despite potentially large individual multipliers.

These results support an existential, model-level logarithmic guard-bit
overhead. They do not verify the repository's actual fixed-point semantics.

## 4. Mathematical object to certificate fields

| Mathematical quantity | Required certificate field | Acceptance rule |
|---|---|---|
| `theta=(t-s)/s` | Exact rational numerator and denominator. | Prove `alpha^2 theta >= 1`; never decide with binary64. |
| `q_*` | Directed upper `q_bar`. | Require `q_* <= q_bar < 1/2` for Woodbury; `<1` suffices only for the residual theorem. |
| `delta_w^sharp` | Directed upper `delta_bar`. | Require `delta_bar` within its allocated tail budget. |
| Retained `N_w` | Exact entries or entry balls plus induced uncertainty `eta_N`. | A midpoint residual is accepted only when `eta_N ||x_hat||` is added. |
| Right-hand side `y` | Exact value or ball plus `eta_y`. | Include `eta_y` in `rho`. |
| Candidate `x_hat` | Finite point vector. | No trust premise; zero, LU, QR, and corrupted candidates are treated identically. |
| Retained residual | Directed `r0 >= ||y_hat-Nw_hat x_hat||`. | Include all arithmetic rounding. |
| Full residual | `rho=r0+eta_y+(eta_N+delta_bar)||x_hat||`. | Outward arithmetic only. |
| Solution radius | `R=rho/(1-q_bar)`. | Accept iff `R <= requested_budget`. |
| Sparse regime | Exact integer comparison. | Require `2w<s`; otherwise reject the fast cost claim. |
| Retry policy | Exact counters/caps. | Exhaustion means failure and whole-level restart, not an unbounded loop. |

## 5. Code and experiment map

### Dependency-free C++ certificate

The current C++ component is implemented in:

- `include/pnm/normalized_inverse.hpp`,
- `src/normalized_inverse.cpp`, and
- `tests/test_certified_normalized_inverse.cpp`.

It constructs retained Gaussian coefficients with the repository's certified
integer exponential evaluator, generates an untrusted fixed-point ordinary-band
LU/rank-`2w` Woodbury candidate, and then recomputes the residual with exact
integer products at scale `2^-2p`.  Its `q`, retained-entry uncertainty,
infinite-tail, candidate norm, residual, and outward solution-radius fields are
explicit.  The test suite injects zero and perturbed candidates, separates the
relaxed certificate domain from the stronger published Neumann domain, and
cross-checks the ties-up convention at even `s`.

The residual option now replaces the published `apply_B` inverse after an
accepted exact certificate.  It halves the candidate, checks the fixed-grid
domain, certifies the complete `D0` interval, and exposes the strict
`ceil(U/2)+5` ULP map bound.  Tensor axes reuse one prepared factorization and
  compose exact dyadic operator-norm bounds.  The same option reaches the
  coprime-DFT/convolution constructions used by Propositions 5.2--5.3 and the
  reduced Proposition-5.4 reconstruction.  The exact forward-`A` row ledger
  and map-norm recurrence make the reduced profile pass the actual numerical
  Proposition-5.2/5.3 envelopes and the quarter-error test.  Its much coarser
  dimension-absorption sufficient diagnostic remains false.  These are finite
  accepted-path theorems, not a uniform solver/runtime theorem.

### Cross-language exact-record replay

`apps/pnm_certificate_replay.cpp` emits exact dyadic inputs, candidates,
retained coefficients, and every integer certificate field.  It also applies
basis probes to force the emitted coefficient table to agree with the private
C++ table.  `python/hvdh_cert/validate_cpp_certificate_replay.py` independently
reconstructs the transcendental operator with 384-bit Arb, replays the integer
identities, encloses the infinite tail, and dense-solves the full ball matrix.
The fixed release grid covers four widths/ranks and 86 coefficients.  This edge
is `COMPUTATIONALLY VERIFIED`; it is deliberately not drawn as a proof from C++
source semantics to the theorem.

### Sparse Arb implementation and dense validation oracle

The in-repository Arb implementation and its separately coded oracle are:

- `python/hvdh_cert/normalized_banded_solve.py`,
- `python/hvdh_cert/adaptive_solver.py`,
- `python/hvdh_cert/validate_normalized_banded_solve.py`, and
- `python/tests/`.

The candidate/certificate path uses sparse circular rows, ordinary-band LU
dictionaries, `O(sw)` selector solves, a `2w` core, and a sparse residual scan.
It therefore realizes the stated `O(sw+w^2)` storage shape.  The validator is
deliberately dense: it independently rebuilds the operator at 352-bit Arb
precision and is not counted in the sparse claim.  Both paths share Arb/FLINT
as an arithmetic trust dependency.

## 6. Trust boundary

The conventional proof trusts ordinary mathematics and the identified
published theorems. A successful finite software certificate additionally
trusts:

1. the semantics of the source language and compiler/interpreter;
2. the directed-rounding contract of the selected ball backend;
3. exact integer/rational serialization of parameters and dyadic radii; and
4. the certificate checker that recomputes every strict comparison.

The midpoint LU routine is deliberately **outside** the trust boundary. Its
only role is to propose a candidate. The dense-Arb oracle is a separately coded
calculation path but shares the Arb/FLINT trust dependency with the Python
producer.  The C++ producer instead uses the repository's integer exponential
backend, so the four-case cross-language replay adds finite arithmetic diversity
without becoming a formal compiler or source-semantics proof.

Nothing here is `LEAN VERIFIED` and no C++ semantics theorem is claimed.

## 7. Adversarial proof audit

| Attack | Result | Disposition |
|---|---|---|
| Retained displacements collide modulo `s`. | The simple band nonzero count and rank argument can fail. | Enforce `2w<s`; the analytic tail itself still sums displacements correctly. |
| Omitted displacements collide into a retained matrix coordinate. | Coordinatewise truncation language can undercount. | Define `E_w` by displacement sum; positivity makes the row-sum tail bound safe. |
| `q` rounds downward at the endpoint. | An invalid inverse or core-conditioning decision is possible. | Compute `q_bar` outward and require the strict representable comparison `q_bar<1/2`. |
| `delta_w` rounds downward. | The full-system residual is understated. | Evaluate numerator, denominator, and division outward; reject an undecidable positive denominator. |
| LU is unstable or returns nonsense. | Candidate error may be large. | Theorem 4.1 remains valid; strict radius acceptance rejects the bad candidate. |
| Residual is computed against midpoint entries only. | Entry radii are omitted. | Add `eta_N||x_hat||` or use a full ball residual. |
| Use an arbitrary `UV^T` factorization. | The claimed `||K||` bound need not follow. | Use the boundary-row injection with `||U||=1`, `||V^T||<=q_bar`. |
| Exact no-pivot existence is confused with implementation stability. | A proof gap remains. | Keep exact algebra `PROVED`, model-level floating stability scoped, and code-level guard constants `CONJECTURED`. |
| `w>=s/2` triggers a dense solve. | Correctness may survive but sparse complexity fails. | Reject the fast path or label a dense run as toy/local only. |
| Same relaxed parameters fall back to published Neumann. | `theta>p/alpha^4` may be false; cost theorem fails. | Restart the entire independent published level with its own parameters. |
| Precision is increased until success without a cap. | Failed attempts can destroy the recurrence. | Require predetermined retry, work, and memory caps. |
| Setup is not reused across tensor fibers. | Claimed per-RHS benefit disappears. | The prepared object is retained once per axis; exact setup and cumulative RHS counters are regression-tested. Uniform recursive-level amortization remains open. |
| Local radius is inserted into the full map without rescaling. | `D`, tensor, and `2^gamma` errors can exceed final rounding budget. | The accepted radius now passes through an exact `J0`, `D0`, tensor-norm, DFT, scaling, convolution, and quarter-error ledger. |

## 8. Missing edges before a full theorem

The following dependency edges are absent and must not be inferred:

```text
local N^-1 enclosure
  ---> complete one-dimensional B under relaxed theta (finite acceptance)
  ---> tensor Theorem 4.1 error recurrence (finite acceptance)
  ---> reduced coprime transform/convolution and exact Proposition-5.4 rounding
  -/-> uniform relaxed prime/parameter theorem
  -/-> bounded whole-level retry and source-level bit cost
  -/-> production recursive contraction
  -/-> end-to-end O(n log n) implementation
```

Closing them requires, at minimum:

1. an explicit fixed-point/ball guard-bit theorem for the source implementation;
2. a uniform accepted-radius and retry theorem (finite composition is closed);
3. whole-level preprocessing amortization and abandoned-work bounds;
4. a complete whole-level fallback with independently valid parameters;
5. a relaxed-gap Section 5 parameter and prime-selection theorem;
6. replacement of the finite guarded dispatcher by a uniform, role-aware
   production parameter family, together with recurrence closure; and
7. continued independent proof and reproducibility audits.
