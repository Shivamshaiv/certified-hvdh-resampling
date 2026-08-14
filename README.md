# Certified HvH Resampling

This repository implements a rigorous residual-certified fast path for the
Gaussian-resampling inverse in Harvey and van der Hoeven's integer-
multiplication algorithm and composes it through a complete reduced
Proposition-5.4 multiplication.  A sparse circular-banded LU/Woodbury solve
produces an **untrusted** candidate.  The candidate is accepted only after an
exact-integer or outward-rounded Arb computation certifies its residual against
the **full, untruncated** normalized Gaussian operator.

The central guarantee is a posteriori.  If \(N=I+E\), \(N_w\) is the retained
circular band, and \(\widehat x\) is any candidate, the checker establishes

\[
 \|\widehat x-N^{-1}y\|_\infty
 \le
 \frac{\|y-N_w\widehat x\|_\infty
       +\Delta_w\|\widehat x\|_\infty}{1-q},
\]

where \(q\) bounds \(\|E\|_\infty\) and the proved Gaussian tail
\(\Delta_w\) bounds \(\|N-N_w\|_\infty\).  Correctness therefore does not
trust the numerical LU factorization, its pivot behavior, or its operation
counter.

The accepted radius is no longer isolated.  The implementation propagates it
through `J0=N^-1/2`, `D0`, exact permutations, tensor axes, the normalized DFT,
convolution, `2^gamma` scaling, and the final quarter-ULP reconstruction test.
The complete one-axis bound is

\[
  \|\widehat Bz-Bz\| < (\lceil U/2\rceil+5)2^{-p},
\]

where `U` is the exact residual certificate's integer radius.  See
[`docs/RESIDUAL_GAUSSIAN_COMPOSITION.md`](docs/RESIDUAL_GAUSSIAN_COMPOSITION.md).

## What is new here

The dated literature audit in
[`docs/NOVELTY_AUDIT.md`](docs/NOVELTY_AUDIT.md) found all of the ingredients
separately: the HvH normalization and inverse bound, the authors' proposal to
use banded LU, cyclic-banded Woodbury solvers, and residual verification.  It
did not locate their combination with an explicit full-operator Gaussian-tail
certificate and a reproducible finite-parameter implementation.

The repository also proves a structural fact useful beyond the a posteriori
check.  In the published relaxed regime, the ordinary band \(B\) and the small
Woodbury core are strictly row diagonally dominant.  Writing
\(N_w=B+UV^T\), if \(\|E\|_\infty\le q<1/2\), then

\[
 \|B^{-1}\|_\infty\le\frac1{1-q},\qquad
 \|V^TB^{-1}U\|_\infty\le\frac q{1-q}<1.
\]

Thus exact no-pivot factorizations of both systems exist and their inverse
norms have explicit bounds.  The conventional proof and its precise scope are
in [`paper/certified_gaussian_inverse.tex`](paper/certified_gaussian_inverse.tex),
with a rendered copy at
[`output/pdf/certified_gaussian_inverse.pdf`](output/pdf/certified_gaussian_inverse.pdf).
The implementation still checks every returned result by residual; it does not
turn this structural lemma into an unproved finite-precision success claim.

The ordinary band, boundary solves, and Woodbury core are now prepared once
per axis and reused across every tensor fibre.  Exact counters distinguish the
one-time setup from per-right-hand-side work.  A relaxed-only executable
profile, `(5,7)->(8,16)` with `alpha=2`, runs the actual splitting,
Agarwal--Cooley, Gaussian, Bluestein/Nussbaumer, point-product, inverse, and
exact-recovery path for operands through 144 bits.

The forward Gaussian error is no longer stamped with the generic `p^2` budget.
If a row retains `q` weights, the exact ledger proves

\[
 e_A < \left\lceil q\frac{3\alpha+1}{\alpha}\right\rceil+1
 \quad\text{ULPs},
 \]

and propagates it with the exact map-norm cap from HvdH Lemma 4.5.  In the
shipped `p=256` profile this gives `225` ULPs per axis and `394` ULPs after two
axes.  The resulting finite trace passes the actual Proposition-5.2 and
Proposition-5.3 numerical envelopes as well as the final `<1/4` recovery test.
The paper's coarser dimension-absorption sufficient inequality still fails for
this tiny `T=128` instance; that failed diagnostic is regression-tested.  The
artifact is therefore a faithful finite operator/reconstruction witness, not a
workstation-scale execution of the asymptotic theorem profile.

Subject to the limitations recorded in the audit, the evidence-backed wording
used for this release is:

> We did not locate another public artifact that combines the HvH normalized
> Gaussian inverse, a sparse banded/Woodbury candidate, a proved full-operator
> Gaussian-tail bound, and a replayable outward residual certificate.

This is a dated search result, not a proof of priority.  A stronger
"first public" sentence remains conditional in the novelty audit until its
listed prepublication checks are complete.

## What it does not claim

- It is **not** a complete practical \(O(n\log n)\) integer multiplier.
- It is **not** the first code for HvH Gaussian resampling; earlier incomplete
  floating-point code exists.
- It is **not** a new generic LU, Woodbury, interval-linear-algebra, NUFFT, or
  Nussbaumer algorithm.
- Passing the finite test grid is `COMPUTATIONALLY VERIFIED`, not a proof of a
  uniform runtime or floating-point stability theorem.
- The `--section5-toy` path exercises a reduced exact reconstruction pipeline
  only.  It prints `theorem_profile=false` and rejects operands above 144 bits.
- The `--section5-residual` path is also a reduced `theorem_profile=false`
  pipeline.  It deliberately uses parameters which fail the published
  Neumann condition and accepts only residual-certified inverses.
- The `--section5-recursive` path is a finite `theorem_profile=false` witness:
  an 800-by-797-bit release case accepts a strictly smaller 336-by-336-bit
  Section-5 child before reaching guarded schoolbook leaves.  It is not a
  uniform recursive parameter family; see
  [`docs/FINITE_RECURSIVE_WITNESS.md`](docs/FINITE_RECURSIVE_WITNESS.md).
- The public Section-5 API rejects caller-supplied `theorem_profile=true`
  records until an authenticated theorem-profile constructor exists.
- The default `pnm_mul` command remains a transparent schoolbook multiplier.

The exact claim boundary is maintained in
[`docs/CLAIM_LEDGER.md`](docs/CLAIM_LEDGER.md),
[`docs/PROOF_MAP.md`](docs/PROOF_MAP.md), and
[`docs/STATUS.md`](docs/STATUS.md).

## Two certificate implementations

### Dependency-free C++ certificate

`ResidualCertifiedNormalizedInverse` uses the repository's own limb integers,
certified Machin/bit-burst exponential evaluator, sparse ordinary-band LU, and
rank-\(2w\) Woodbury correction.  The candidate arithmetic is deliberately
untrusted.  Verification recomputes the residual with exact integer products at
scale \(2^{-2p}\), adds certified coefficient and infinite-tail error, and
performs the final division with outward rounding.

Public Gaussian-map APIs now enforce the fixed-grid closed-unit-disk
precondition instead of merely recording it in a trace.

### Arb formulation and adversarial oracle

The Python package `hvdh-cert` supplies a genuinely sparse
\(O(sw+w^2)\)-storage candidate/certificate path using pinned
`python-flint==0.9.0` (FLINT 3.6.0).  A separately coded validator constructs a
dense 352-bit Arb oracle, explicitly sums displacements \(-10\ldots10\),
encloses the remaining infinite tail by a second derivation, and solves with
`acb_mat.solve`.

The validator is independent in formulation and code path, but shares the Arb
arithmetic backend.  It is not described as arithmetically independent.

Current deterministic evidence:

| Check | Result | Status |
|---|---:|---|
| Python unit/regression tests | 35/35 | `COMPUTATIONALLY VERIFIED` |
| Dense-Arb adversarial grid | 90/90 accepted and cross-checked | `COMPUTATIONALLY VERIFIED` |
| Dense-oracle containment failures | 0 | `COMPUTATIONALLY VERIFIED` |
| Worst candidate error / certified error bound | 0.87685491687548034 | diagnostic |
| Sparse layout at \(s=127,w=3\) | exactly 889 stored band entries | `COMPUTATIONALLY VERIFIED` |
| Cross-language C++/Arb replay | 4/4 exact records, 86 coefficients | `COMPUTATIONALLY VERIFIED` |
| Complete-map C++/Arb replay | 5/5 records, six mutation regressions | `COMPUTATIONALLY VERIFIED` |
| Forward-`A` C++/Arb replay | 4/4 axes, 48/48 rows, six mutation regressions | `COMPUTATIONALLY VERIFIED` |
| Complete residual composition groups | 9/9 | `COMPUTATIONALLY VERIFIED` |
| Relaxed Proposition-5.4 bigint oracle | exact through 144-bit profile limit | `COMPUTATIONALLY VERIFIED` |

The cross-language check runs the C++ emitter
`pnm_certificate_replay`, independently rebuilds the transcendental operator
with pinned Arb (including the even-\(s\) ties-up case), replays every integer
certificate identity, encloses the infinite tail, and dense-solves the full
operator.  It is deliberately described as finite replay evidence, not a
source-correctness proof.

A separate `pnm_forward_a_replay` emitter exposes the exact open-cutoff row
plans and sharpened `A=S/2` ledgers.  Its independently coded 640-bit Arb
checker sums the full periodic Gaussian, encloses every remaining translate,
and verifies all 48 output rows for the two shipped axes at `p=104` and
`p=256`.  This finite replay supports the new forward bound without converting
it into a source-refinement or asymptotic claim.

See [`docs/REPRODUCIBILITY.md`](docs/REPRODUCIBILITY.md) for the exact commands
and trust boundary.

## Build and run

The C++ implementation requires a C++20 compiler and CMake.

```bash
cmake -S . -B build -DCMAKE_BUILD_TYPE=Release
cmake --build build --parallel 2
ctest --test-dir build --output-on-failure
```

Run the ordinary exact multiplier:

```bash
./build/pnm_mul 123456789abcdef fedcba987654321
```

Exercise the explicitly non-theorem Section-5 toy pipeline:

```bash
./build/pnm_mul --section5-toy 123456789abcdef fedcba987654321
```

Exercise the complete relaxed residual pipeline:

```bash
./build/pnm_mul --section5-residual 123456789abcdef fedcba987654321
```

Replay the genuine finite recursive witness against Python bigint:

```bash
python tools/verify_recursive_witness.py --binary ./build/pnm_mul
```

Install and test the Arb certificate layer in an isolated environment:

```bash
python -m venv .venv
. .venv/bin/activate
python -m pip install --disable-pip-version-check -e .
python -m unittest discover -s python/tests -p 'test_*.py' -v
hvdh-cert-validate
hvdh-cert-benchmark
python -m hvdh_cert.validate_cpp_certificate_replay \
  --binary ./build/pnm_certificate_replay
python -m hvdh_cert.validate_cpp_gaussian_composition \
  --binary ./build/pnm_gaussian_composition_replay
python -m hvdh_cert.validate_cpp_forward_a \
  --binary ./build/pnm_forward_a_replay
python tools/verify_external_explicit_a.py
```

The benchmark command reports finite structural counts and timing diagnostics;
it does not infer asymptotic complexity from four data points.

## Repository map

```text
include/pnm, src/       dependency-free C++ arithmetic and certificates
python/hvdh_cert/       sparse Arb implementation and adaptive driver
python/tests/           deterministic regression and certificate tests
tests/                  C++ tests and Python bigint oracles
paper/                  finite theorem and proof with explicit hypotheses
docs/                   claim, literature, proof, and reproducibility audits
proof/                  broader multiplier proof-obligation ledger
tools/                  proof-status and source-policy checks
```

The repository retains the user's earlier experimental implementation of
Sections 2--5 as a broader research base.  Its machine-readable ledger remains
honest about the missing prime-selection, recurrence, and end-to-end recursive
multiplier obligations.  The certified resampling result does not depend on
calling that broader project complete.

## Primary reference

David Harvey and Joris van der Hoeven, *Integer multiplication in time
\(O(n\log n)\)*, Annals of Mathematics 193 (2021), no. 2, 563--617,
[doi:10.4007/annals.2021.193.2.4](https://doi.org/10.4007/annals.2021.193.2.4).

This project is MIT licensed.  Please cite the software using
[`CITATION.cff`](CITATION.cff) and cite the original algorithm separately.
