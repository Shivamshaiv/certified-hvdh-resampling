# Certified Gaussian inverse claim ledger

Last audited: 2026-08-14

Scope: the normalized one-dimensional inverse `N^{-1}` used in Section 4.2 of
Harvey--van der Hoeven. The conventional proofs are in
[`paper/certified_gaussian_inverse.tex`](../paper/certified_gaussian_inverse.tex).
This ledger does not upgrade the status of the full C++ project or replace
`proof/obligations.json` as the code-level release gate.

Status vocabulary:

- `KNOWN`: imported from an identified published source.
- `PROVED`: established by a conventional proof in the theorem package, with
  every external dependency named.
- `COMPUTATIONALLY VERIFIED`: finite software evidence only.
- `CONJECTURED`: mathematically plausible but missing a required uniform proof
  or source-level refinement.
- `OPEN`: an obligation for which this package makes no positive claim.
- `LEAN VERIFIED`: reserved for a compiled Lean theorem without placeholders;
  no claim below has this status.

## Current claims

| ID | Statement | Status | Evidence and exact scope |
|---|---|---|---|
| `CGI-K1` | For the normalized Section 4.2 system `N = I + E`, if `alpha^2 theta >= 1`, then `||E||_inf < 2.01 exp(-pi alpha^2 theta/2) < 1/2`. | `KNOWN` | Harvey--van der Hoeven, Lemma 4.6. This is the sole imported analytic inverse estimate. |
| `CGI-K2` | `D N^{-1} C` is a left inverse of the selected resampling matrix `T`, under the paper's coprimality and normalization definitions. | `KNOWN` | Harvey--van der Hoeven, equation (4.2) and Proposition 4.7(i). |
| `CGI-P1` | The omitted displacements `|h| > w` satisfy the sharp explicit tail bound `delta_w^sharp` displayed in Theorem 3.2 of the package. | `PROVED` | Lemma 3.1 and Theorem 3.2 give a termwise Gaussian majorant and sum an explicit geometric series. No floating-point decision enters the proof. |
| `CGI-P2` | For `alpha >= 2`, a `2^-p` tail needs band width `w = O(1 + sqrt(p)/alpha)`, with an explicit sufficient inequality. | `PROVED` | Corollary 3.3. This replaces the weaker `O(sqrt(p))` consequence of the theta-only tail near `alpha^2 theta = 1`. |
| `CGI-P3` | Any candidate `x_hat` is enclosed by `(r0 + eta_y + (eta_N + Delta_w)||x_hat||)/(1-q_bar)` when all quantities are outward upper bounds. | `PROVED` | Theorem 4.1. The candidate generator is not trusted; matrix and right-hand-side uncertainty are explicit. |
| `CGI-P4` | If `2w < s`, the truncated system is an ordinary band plus a rank-at-most-`2w` corner correction. | `PROVED` | Section 5 defines the boundary-row injection and exact factorization `R = U V^T`. The condition prevents retained-displacement collisions. |
| `CGI-P5` | With `q_bar < 1/2`, the ordinary band `B` and Woodbury core `H` are uniformly invertible and strictly row diagonally dominant, with `||B^-1|| <= 1/(1-q_bar)` and `||H^-1|| <= (1-q_bar)/(1-2q_bar)`. | `PROVED` | Proposition 5.1. The norm estimate uses the specific boundary-row factorization `||U||=1`, `||V^T||<=q_bar`; it is not asserted for an arbitrary rank factorization. |
| `CGI-P6` | Exact no-pivot LU factorizations of `B` and `H` exist. | `PROVED` | Strict row diagonal dominance passes to leading principal submatrices, so all leading principal minors are nonzero. |
| `CGI-P7` | The sparse Woodbury layout has setup `O(sw^2+w^3)`, per-right-hand-side work `O(sw+w^2)`, and storage `O(sw+w^2)` scalar words. | `PROVED` | Theorem 6.1, in exact scalar-operation counts. It excludes transcendental-entry cost unless the stated per-entry hypothesis is added. |
| `CGI-P8` | In the standard textbook floating-point model, diagonal-dominance growth bounds and uniform conditioning imply an existential `P = p + O(log s + log p)` candidate precision for a `2^-p` residual. | `PROVED` (model-level only) | Higham, Theorems 9.3, 9.4, 9.9 and equation (9.17), composed with Proposition 5.1. This is not an explicit fixed-point constant and is not a C++ refinement theorem. |
| `CGI-P9` | A budget-capped failed fast attempt followed by a restart of an independent complete published recursive level preserves the published asymptotic bound up to a constant factor. | `PROVED` (conditional) | Proposition 7.2. The premises require a complete fallback, a proved attempt cap, and a composition theorem for accepted local radii; the current project does not yet satisfy them. |
| `CGI-CV1` | The in-repository Arb implementation's residual boxes contain separately computed dense-Arb solutions on its fixed adversarial grid. | `COMPUTATIONALLY VERIFIED` | `python/hvdh_cert/validate_normalized_banded_solve.py`: 90 finite cases from nine coprime `(s,t,alpha)` triples, all permitted widths through four, and three exact rational right-hand sides. Pinned backend: python-flint 0.9.0 / FLINT 3.6.0. The oracle is independently formulated but shares the Arb backend. |
| `CGI-CV2` | The operation-proxy sweep exhibits amortization after four right-hand sides in three recorded moderate cases. | `COMPUTATIONALLY VERIFIED` | `python/hvdh_cert/normalized_banded_sweep.py`: `(31,41,3)`, `(47,61,3)`, `(63,80,3)`. The proxy excludes Gaussian construction, certification, allocation, and scalar bit costs. |
| `CGI-CV3` | Too-small widths, truncated Neumann iteration caps, a deliberately bad candidate, invalid gap parameters, work-cap exhaustion, and candidate-solver failure are rejected rather than silently accepted. | `COMPUTATIONALLY VERIFIED` | The 22 deterministic tests under `python/tests/` and the 90-case validation suite. These are finite failure-path tests. |
| `CGI-CV4` | The C++ integer certificate accepts honest candidates and rejects zero/perturbed candidates, including an even-`s` cross-check of the paper's ties-up nearest-integer convention. | `COMPUTATIONALLY VERIFIED` | `tests/test_certified_normalized_inverse.cpp`; acceptance recomputes an exact `2p`-scale residual and certified coefficient/tail majorants. The test is also exercised under ASan/UBSan. |
| `CGI-CV5` | The claimed Python candidate/certifier path stores exactly `s(2w+1)` circular-band entries and does not allocate or scan a dense `s`-by-`s` matrix. | `COMPUTATIONALLY VERIFIED` | Sparse-layout regression in `python/tests/test_normalized_banded_solve.py` and the finite structural benchmark in `python/hvdh_cert/benchmark_sparse_solver.py`. The separately coded dense oracle is excluded from this path. |
| `CGI-CV6` | Exact records emitted by the dependency-free C++ certificate are contained by a separately coded 384-bit Arb reconstruction of the full normalized operator. | `COMPUTATIONALLY VERIFIED` | `apps/pnm_certificate_replay.cpp` and `python/hvdh_cert/validate_cpp_certificate_replay.py`: 4/4 cases (`w=0,1,2,3`, including even `s`), 86/86 retained coefficients, exact replay of every integer certificate identity, basis probes of the private C++ table, explicit infinite-tail and `q` checks, and dense-solution containment. This is finite cross-language evidence, not a C++ semantics proof. |
| `CGI-C1` | A concrete coefficient `g` in `P = p + g` suffices for the project's fixed-point/ball implementation at every valid `(s,t,alpha,w,p)`. | `CONJECTURED` | Model-level stability is available, but entry approximation, rounded construction of `H`, actual band loops, triangular solves, and residual arithmetic need a source-level proof with explicit constants. |
| `CGI-C2` | The residual-certified path has the complete Section 4.4.2 bit costs, including certified transcendental entries and the source implementation's finite-precision behavior. | `CONJECTURED` | The exact scalar-operation/storage theorem and sparse data layout are present, but an explicit source-level guard coefficient and full bit-cost refinement remain open. |
| `CGI-O1` | The local inverse radius composes with `D`, `C`, `P_s`, `P_t`, `S`, the DFT, tensorization, and `2^gamma` scaling under the relaxed gap. | `OPEN` | Requires a new complete finite error ledger. |
| `CGI-O2` | The optimized relaxed-gap Section 5 branch closes an end-to-end multiplication recurrence. | `OPEN` | Prime selection, scaling, precision, preprocessing amortization, exact reconstruction, retry charging, and the full recursive dispatcher remain unresolved. |
| `CGI-O3` | The fast path is novel. | `OPEN` | Novelty is not inferred from this proof package and requires the separate literature audit. |
| `CGI-O4` | Any theorem here is formally verified. | `OPEN` | No Lean file is supplied; nothing is `LEAN VERIFIED`. |

## Claims explicitly not made

1. The Python/Arb and dependency-free C++ certificates are distinct
   implementations with different trusted arithmetic bases.  The finite
   cross-language replay materially strengthens their agreement, but remains
   neither a formal semantics proof nor a uniform source-level refinement
   theorem.
2. A successful residual certificate is not a stability theorem for the
   midpoint LU routine; it is an a-posteriori correctness certificate for one
   returned candidate.
3. The deliberately dense 352-bit Arb oracle is validation evidence, not part
   of the sparse cost claim.
4. The endpoint condition `alpha^2 theta >= 1` does not imply the published
   Proposition 4.7 iteration-count condition `theta > p/alpha^4`.
5. The local theorem does not reduce the paper's global finite cutoff and does
   not by itself yield `O(n log n)` multiplication.

## Primary sources

- David Harvey and Joris van der Hoeven, [*Integer multiplication in time
  O(n log n)*](https://doi.org/10.4007/annals.2021.193.2.4), Annals of
  Mathematics 193 (2021), Sections 4.2--4.4.
- Nicholas J. Higham, [*Accuracy and Stability of Numerical Algorithms*, second
  edition](https://doi.org/10.1137/1.9780898718027), SIAM, 2002, Sections
  9.3, 9.5, and 9.7.
