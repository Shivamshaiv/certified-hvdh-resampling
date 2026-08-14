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
| `CGI-K1` | For the normalized Section 4.2 system `N = I + E`, HvdH prove `||E||_inf < 2.01 exp(-pi alpha^2 theta/2)`; their Section 4.4.2 relaxed regime is strict `alpha^2 theta > 1`. The package also admits the equality endpoint after checking the same displayed majorant and an outward finite `q<1` certificate. | `KNOWN` for the published strict regime; `PROVED` for the endpoint extension | Harvey--van der Hoeven, Lemma 4.6 and Section 4.4.2; the endpoint is a repository corollary, not attributed verbatim to the paper. |
| `CGI-K2` | `D N^{-1} C` is a left inverse of the selected resampling matrix `T`, under the paper's coprimality and normalization definitions. | `KNOWN` | Harvey--van der Hoeven, equation (4.2) and Proposition 4.7(i). |
| `CGI-P1` | The omitted displacements `|h| > w` satisfy the sharp explicit tail bound `delta_w^sharp` displayed in Theorem 3.2 of the package. | `PROVED` | Lemma 3.1 and Theorem 3.2 give a termwise Gaussian majorant and sum an explicit geometric series. No floating-point decision enters the proof. |
| `CGI-P2` | For `alpha >= 2`, a `2^-p` tail needs band width `w = O(1 + sqrt(p)/alpha)`, with an explicit sufficient inequality. | `PROVED` | Corollary 3.3. This replaces the weaker `O(sqrt(p))` consequence of the theta-only tail near `alpha^2 theta = 1`. |
| `CGI-P3` | Any candidate `x_hat` is enclosed by `(r0 + eta_y + (eta_N + Delta_w)||x_hat||)/(1-q_bar)` when all quantities are outward upper bounds. | `PROVED` | Theorem 4.1. The candidate generator is not trusted; matrix and right-hand-side uncertainty are explicit. |
| `CGI-P4` | If `2w < s`, the truncated system is an ordinary band plus a rank-at-most-`2w` corner correction. | `PROVED` | Section 5 defines the boundary-row injection and exact factorization `R = U V^T`. The condition prevents retained-displacement collisions. |
| `CGI-P5` | With `q_bar < 1/2`, the ordinary band `B` and Woodbury core `H` are invertible and strictly row diagonally dominant, with `||B^-1|| <= 1/(1-q_bar)` and `||H^-1|| <= (1-q_bar)/(1-2q_bar)`. These bounds are uniform only when `1/2-q_bar` has a fixed positive margin. | `PROVED` | Proposition 5.1. The norm estimate uses the specific boundary-row factorization `||U||=1`, `||V^T||<=q_bar`; it is not asserted for an arbitrary rank factorization. |
| `CGI-P6` | Exact no-pivot LU factorizations of `B` and `H` exist. | `PROVED` | Strict row diagonal dominance passes to leading principal submatrices, so all leading principal minors are nonzero. |
| `CGI-P7` | The sparse Woodbury layout has setup `O(sw^2+w^3)`, per-right-hand-side work `O(sw+w^2)`, and storage `O(sw+w^2)` scalar words. | `PROVED` | Theorem 6.1, in exact scalar-operation counts. It excludes transcendental-entry cost unless the stated per-entry hypothesis is added. |
| `CGI-P8` | In the standard textbook floating-point model, if `q_bar <= 1/2-c` for a fixed `c>0`, diagonal-dominance growth bounds and conditioning imply an existential `P = p + O(log s + log p)` candidate precision for a `2^-p` residual. | `PROVED` (model-level only) | Higham, Theorems 9.3, 9.4, 9.9 and equation (9.17), composed with Proposition 5.1. The hidden constant depends on `c`; this is not an explicit fixed-point constant or a C++ refinement theorem. |
| `CGI-P9` | A budget-capped failed fast attempt followed by a restart of an independent complete published recursive level preserves the published asymptotic bound up to a constant factor. | `PROVED` (conditional) | Proposition 7.2. The premises require a complete fallback, a proved attempt cap, and a composition theorem for accepted local radii; the current project does not yet satisfy them. |
| `CGI-P10` | If the normalized inverse certificate accepts radius `U`, the complete one-dimensional map `B = P_s^-1 D0 (N^-1/2) C P_t` has strict error `< (ceil(U/2)+5) 2^-p`, provided the two executable unit-disk interval checks pass. | `PROVED` | [`RESIDUAL_GAUSSIAN_COMPOSITION.md`](RESIDUAL_GAUSSIAN_COMPOSITION.md), Section 1. Permutations/copies are exact; half-rounding adds `<1` ULP; the certified diagonal and rounded product add `<4` ULP. |
| `CGI-P11` | Accepted one-axis radii compose through a tensor by `R_(i+1)=ceil(L_i R_i)+e_i`, where the exact dyadic certificate has `L_i >= ||B_i||` and requires `L_i<=1`. | `PROVED` | [`RESIDUAL_GAUSSIAN_COMPOSITION.md`](RESIDUAL_GAUSSIAN_COMPOSITION.md), Section 2. Layouts are exact and every intermediate computed fibre is checked in the fixed-grid domain. |
| `CGI-P12` | The coprime DFT and convolution propagate the actually reported map errors through scaling, and Proposition 5.4 accepts only when the resulting exact instance-specific radius implies `<1/4`. The paper's Proposition-5.2/5.3 numerical envelopes and its coarser dimension-absorption shortcut are recorded separately. | `PROVED` (finite accepted path) | The residual option is threaded through `coprime_transform.cpp` and `integer_reduction.cpp`. With the sharp forward ledger, the shipped profile passes both numerical envelopes and exact reconstruction even though its dimension-absorption sufficient diagnostic is false. This is not a uniform parameter-generation or runtime theorem. |
| `CGI-P13` | If a one-dimensional forward Gaussian row retains `q` terms, its fixed-grid error is `<ceil(q(3 alpha+1)/alpha)+1` ULPs, with `q<=2 alpha ceil(sqrt(p))`; tensor errors compose using `||A||<(alpha+1)/(2alpha)`. | `PROVED` | Certified exponential error contributes `<q(alpha+1)/alpha`, rounded complex products contribute `<2q`, and the complete omitted tail contributes `<1` ULP. The implementation computes the actual maximum row count and exact dyadic norm cap. |
| `CGI-CV1` | The in-repository Arb implementation's residual boxes contain separately computed dense-Arb solutions on its fixed adversarial grid. | `COMPUTATIONALLY VERIFIED` | `python/hvdh_cert/validate_normalized_banded_solve.py`: 90 finite cases from nine coprime `(s,t,alpha)` triples, all permitted widths through four, and three exact rational right-hand sides. Pinned backend: python-flint 0.9.0 / FLINT 3.6.0. The oracle is independently formulated but shares the Arb backend. |
| `CGI-CV2` | The operation-proxy sweep exhibits amortization after four right-hand sides in three recorded moderate cases. | `COMPUTATIONALLY VERIFIED` | `python/hvdh_cert/normalized_banded_sweep.py`: `(31,41,3)`, `(47,61,3)`, `(63,80,3)`. The proxy excludes Gaussian construction, certification, allocation, and scalar bit costs. |
| `CGI-CV3` | Too-small widths, truncated Neumann iteration caps, a deliberately bad candidate, invalid gap parameters, work-cap exhaustion, and candidate-solver failure are rejected rather than silently accepted. | `COMPUTATIONALLY VERIFIED` | The 22 deterministic tests under `python/tests/` and the 90-case validation suite. These are finite failure-path tests. |
| `CGI-CV4` | The C++ integer certificate accepts honest candidates and rejects zero/perturbed candidates, including an even-`s` cross-check of the paper's ties-up nearest-integer convention. | `COMPUTATIONALLY VERIFIED` | `tests/test_certified_normalized_inverse.cpp`; acceptance recomputes an exact `2p`-scale residual and certified coefficient/tail majorants. The test is also exercised under ASan/UBSan. |
| `CGI-CV5` | The claimed Python candidate/certifier path stores exactly `s(2w+1)` circular-band entries and does not allocate or scan a dense `s`-by-`s` matrix. | `COMPUTATIONALLY VERIFIED` | Sparse-layout regression in `python/tests/test_normalized_banded_solve.py` and the finite structural benchmark in `python/hvdh_cert/benchmark_sparse_solver.py`. The separately coded dense oracle is excluded from this path. |
| `CGI-CV6` | Exact records emitted by the dependency-free C++ certificate are contained by a separately coded 384-bit Arb reconstruction of the full normalized operator. | `COMPUTATIONALLY VERIFIED` | `apps/pnm_certificate_replay.cpp` and `python/hvdh_cert/validate_cpp_certificate_replay.py`: 4/4 cases (`w=0,1,2,3`, including even `s`), 86/86 retained coefficients, exact replay of every integer certificate identity, basis probes of the private C++ table, explicit infinite-tail and `q` checks, and dense-solution containment. This is finite cross-language evidence, not a C++ semantics proof. |
| `CGI-CV7` | Prepared band/Woodbury factors are built once and reused across distinct right-hand sides and all tensor fibres. | `COMPUTATIONALLY VERIFIED` | Dedicated C++ regressions cover `w=0,1,2,3`, odd/even `s`, two independent right-hand sides, and two complete tensor invocations. Setup count remains one while exact per-RHS/cumulative counters increase. |
| `CGI-CV8` | The complete residual `B` map executes in a relaxed-only regime, both `A` and `B` preserve the `d p^2` tensor envelope, and the result feeds the complete coprime-DFT operator chain. | `COMPUTATIONALLY VERIFIED` | `tests/test_residual_gaussian_composition.cpp`: exact open-cutoff row counts, strong-domain comparison, relaxed `(5,8,2)`, two-dimensional `(5,7)->(8,16)`, strict-budget rejection, and a finite pass of the actual Proposition-5.2 envelope despite failure of its dimension-absorption shortcut. The independent full-map Arb replay passes 5/5 cases. |
| `CGI-CV9` | The reduced relaxed profile performs exact integer multiplication through the operator and reconstruction stages used in Propositions 5.2--5.4. | `COMPUTATIONALLY VERIFIED` | `pnm_mul --section5-residual`; profile `(5,7)->(8,16)`, `alpha=2`, `p=256`, widths `(2,3)`, up to 144-bit operands. Every Neumann predicate is false. The actual Proposition-5.2 forward traces are `79167491`, `79167491`, and `79036419` ULPs; Proposition 5.3 is `16615998213 < 1924145348608` ULPs; exact `<1/4` reconstruction and the bigint oracle pass. Unauthenticated `theorem_profile=true` profiles are rejected. |
| `CGI-CV10` | A finite backend passes Section 5 back into itself and accepts a strictly smaller recursive Section-5 product. | `COMPUTATIONALLY VERIFIED` | [`FINITE_RECURSIVE_WITNESS.md`](FINITE_RECURSIVE_WITNESS.md): the 800x797-bit root accepts one 336x336-bit child, records two attempts/two acceptances, then terminates through counted fallbacks. C++ schoolbook and black-box Python bigint oracles agree. Every route is `theorem_profile=false`. |
| `CGI-CV11` | Exact forward-Gaussian records emitted by C++ satisfy the sharpened row ledger and contain an independently reconstructed full-periodic `A=S/2` map. | `COMPUTATIONALLY VERIFIED` | `apps/pnm_forward_a_replay.cpp` and `python/hvdh_cert/validate_cpp_forward_a.py`: 4/4 axes, 48/48 target rows, precisions 104 and 256, rigorous infinite-tail enclosures at 640-bit Arb precision, exact open-cutoff row counts, `155`/`225` ULP bounds, dyadic `3/4` norm cap, and six rejected mutations. This is finite cross-language evidence, not a source-semantics theorem. |
| `CGI-C1` | A concrete coefficient `g` in `P = p + g` suffices for the project's fixed-point/ball implementation at every valid `(s,t,alpha,w,p)`. | `CONJECTURED` | Model-level stability is available, but entry approximation, rounded construction of `H`, actual band loops, triangular solves, and residual arithmetic need a source-level proof with explicit constants. |
| `CGI-C2` | The residual-certified path has the complete Section 4.4.2 bit costs, including certified transcendental entries and the source implementation's finite-precision behavior. | `CONJECTURED` | The exact scalar-operation/storage theorem and sparse data layout are present, but an explicit source-level guard coefficient and full bit-cost refinement remain open. |
| `CGI-O1` | The local inverse radius composes with `D`, `C`, `P_s`, `P_t`, `S`, the DFT, tensorization, and `2^gamma` scaling under the relaxed gap for every finitely accepted execution. | `PROVED` | Claims `CGI-P10`--`CGI-P13`. This is an exact instance-error theorem, not a uniform solver-success, source-level bit-cost, or recursive retry theorem. |
| `CGI-O2` | The optimized relaxed-gap Section 5 branch closes an end-to-end multiplication recurrence. | `OPEN` | Exact finite reconstruction and a guarded nested dispatcher now exist. Prime selection, uniform scaling/precision schedules, preprocessing amortization, residual retry charging, source-level costs, and recurrence closure remain unresolved. |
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
