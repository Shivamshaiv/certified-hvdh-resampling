# Certified HvH Resampling

This repository implements a narrowly scoped but rigorous fast path for the
one-dimensional Gaussian-resampling inverse in Harvey and van der Hoeven's
integer-multiplication algorithm.  A sparse circular-banded LU/Woodbury solve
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
| Python unit/regression tests | 22/22 | `COMPUTATIONALLY VERIFIED` |
| Dense-Arb adversarial grid | 90/90 accepted and cross-checked | `COMPUTATIONALLY VERIFIED` |
| Dense-oracle containment failures | 0 | `COMPUTATIONALLY VERIFIED` |
| Worst candidate error / certified error bound | 0.87685491687548034 | diagnostic |
| Sparse layout at \(s=127,w=3\) | exactly 889 stored band entries | `COMPUTATIONALLY VERIFIED` |
| Cross-language C++/Arb replay | 4/4 exact records, 86 coefficients | `COMPUTATIONALLY VERIFIED` |

The cross-language check runs the C++ emitter
`pnm_certificate_replay`, independently rebuilds the transcendental operator
with pinned Arb (including the even-\(s\) ties-up case), replays every integer
certificate identity, encloses the infinite tail, and dense-solves the full
operator.  It is deliberately described as finite replay evidence, not a
source-correctness proof.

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
