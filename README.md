# provable-nlogn-mul

A research-grade, self-contained C++ implementation project for the unconditional
Harvey--van der Hoeven integer-multiplication algorithm with target bit complexity

\[
M(n)=O(n\log n).
\]

The governing rule of this repository is **no theorem claim without a code-level
proof ledger**.  The published algorithm says that every hidden constant is in
principle effectively computable, but it deliberately does not optimize or fully
spell out those constants.  This project turns that existence statement into an
executable, auditable artifact.

> **Current status: Milestone 0 foundation complete; early Milestone 1, not a
> complete HvdH multiplier.**
>
> `pnm_mul` currently uses the repository's self-contained schoolbook backend.
> The fixed-point foundation, the critical Kronecker-substitution primitive
> from Lemma 2.5, the one-dimensional synthetic FFT from Lemma 3.2, the
> multidimensional tensor transform from Proposition 3.3, and the normalized
> synthetic-ring convolution from Proposition 3.4 are executable.  The
> complex-ring transfer and Bluestein layer, complex exponential kernels,
> Gaussian resampling, prime selection, and the final recursive dispatcher
> remain open proof obligations.  See
> [`docs/STATUS.md`](docs/STATUS.md).

## Why the conservative baseline first

Sections 2--5 of the Annals paper give the unconditional construction in detail.
The final proof uses

- dimension `d = 1729`;
- base threshold `n0 = 2^(d^12)`;
- chunk size `b = ceil(log2 n)`;
- working precision `p = 6b`;
- normalized recurrence factor `1728 / (d - 1/2) = 3456/3457 < 0.9998`.

Section 5.4 sketches seven optimizations that reduce the recurrence constant from
`1728` to `8 + epsilon`, but does not work those modifications out at the same
level of detail.  We therefore begin with the fully specified baseline.  An
optimized profile will be admitted only after every extra constant and proof
obligation is made explicit.

The baseline is *galactic*: its recursive branch cannot be reached on physical
hardware.  That does not make the implementation vacuous.  It means we need two
execution modes later in the project:

1. a theorem profile that follows the published constants exactly; and
2. reduced toy profiles that exercise the same code paths at small sizes without
   being advertised as asymptotic proofs.

## What is executable now

- Dependency-free unsigned big integers using little-endian 32-bit limbs.
- Signed-magnitude integers with truncation toward zero.
- Fixed-point complex arithmetic implementing the constructions underlying
  Lemmas 2.1, 2.2, and 2.4.
- A linear-layout Kronecker pack/unpack implementation of Lemma 2.5 for
  `C[y]/(y^r + 1)`, using at most four calls to a pluggable integer-multiplication
  backend and audited operand bound `3rp`.
- The normalized one-dimensional synthetic FFT of Lemma 3.2, for both exponent
  signs, with exact radix-two event counts and a `log2(t)` ULP error certificate.
- Proposition 3.3's multidimensional tensor transform in explicit row-major
  storage, with exact gather/scatter counts and a `log2(N)` ULP certificate.
- Proposition 3.4's complete synthetic-ring convolution pipeline, with an
  at-most-`4T/r` recursive-product budget, `3rp` operand certificates, and a
  generated error bound implying the paper's published bound.
- Exact verification of the paper's baseline threshold exponent and contraction
  fraction, without floating point in the proof decision.
- Deterministic C++ tests, randomized Python-oracle tests, sanitizers, and source
  policy checks that reject hidden external bigint dependencies.

## Build and run

```bash
cmake -S . -B build -G Ninja -DCMAKE_BUILD_TYPE=Release
cmake --build build
ctest --test-dir build --output-on-failure
```

Multiply two hexadecimal integers:

```bash
./build/pnm_mul 123456789abcdef fedcba987654321
```

Use decimal input and output:

```bash
./build/pnm_mul --decimal 12345678901234567890 98765432109876543210
```

Print the executable constant and Section 2--3 certificates:

```bash
./build/pnm_verify
```

Inspect the machine-readable proof ledger:

```bash
python3 tools/proof_status.py
```

## Repository structure

```text
include/pnm, src/       C++ arithmetic and algorithmic modules
apps/                   command-line executables
proof/obligations.json machine-readable code-to-proof ledger
docs/                   proof plan, constant ledger, cost model, and status
tests/                  deterministic C++ and Python-oracle tests
tools/                  proof/status and source-policy checks
```

## Definition of “proved implementation”

The repository will call the implementation complete only when all of the
following are simultaneously true:

1. **Functional correctness:** every module has a mathematical specification,
   deterministic tests, randomized oracle tests where possible, and end-to-end
   multiplication agrees with an independent oracle.
2. **No complexity outsourcing:** all asymptotically large integer products route
   through the repository's recursive backend.  GMP, Boost.Multiprecision, and
   compiler bigints are forbidden in production code.
3. **Numerical correctness:** every fixed-point operation has a concrete rounding
   rule and an integer-valued error certificate sufficient for exact final
   reconstruction.
4. **Code-level cost proof:** loops, packing, data motion, transforms, recursive
   calls, and parameter selection are mapped to explicit bit-operation bounds.
5. **Recurrence closure:** the constants generated by the implementation imply a
   contraction for `T(n)=M(n)/(n log n)` and an explicit induction threshold.
6. **Claim discipline:** CI fails if a release marked `proved` contains an open
   blocker in `proof/obligations.json`.

## Primary reference

David Harvey and Joris van der Hoeven, *Integer multiplication in time
O(n log n)*, Annals of Mathematics 193 (2021), no. 2, 563--617,
DOI: 10.4007/annals.2021.193.2.4.

The paper itself is not vendored in this repository.  Equation and lemma labels in
comments refer to that publication.
