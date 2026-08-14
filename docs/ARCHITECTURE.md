# Architecture

## Core types

- `BigUInt`: little-endian base-`2^32` unsigned integer.
- `SignedBigInt`: signed magnitude; right shifts truncate toward zero.
- `FixedComplex`: exact dyadic complex number `2^-p (x + i y)`.
- `SyntheticRingElement`: coefficient vector in `C[y]/(y^r+1)`.
- `MultiplicationBackend`: auditable boundary for every large integer product.

## Lemma 2.5 data path

```text
r fixed-point coefficients
   | split real and imaginary integer coordinates
   v
U0(y), U1(y), V0(y), V1(y)
   | linear-layout balanced packing at y = 2^(3p)
   v
four signed integers of at most 3rp bits
   | at most four backend multiplications
   v
balanced base-2^(3p) unpacking
   | negacyclic reduction modulo y^r + 1
   | divide by 2^p r, truncating toward zero
   v
rho(uv/r) in the fixed-point synthetic ring
```

Packing does not repeatedly shift an ever-growing bigint.  It writes disjoint bit
slots directly into limb arrays.  Unpacking reads fixed windows from an immutable
magnitude and propagates a one-bit balanced-radix carry.  This structure is chosen
specifically so that the nonmultiplicative work can be bounded by `O(rp)` rather
than accidentally becoming quadratic.

## Transform data-layout discipline

The transform code will operate on explicit tensor descriptors:

```text
shape, strides, logical dimension order, coefficient ring, precision
```

A view may describe a permutation, but an operation that requires physically
contiguous slices must invoke a charged transposition/rearrangement primitive.
This prevents a C++ random-access implementation from hiding data-motion costs
that matter in the multitape-Turing proof.

## Synthetic transform layer

`SyntheticRingElement` is the coefficient container for
`R = C[y]/(y^r+1)`.  `synthetic_fft_normalized` now implements Lemma 3.2's
one-dimensional normalized transform using only Lemma 2.1 butterflies and exact
signed coefficient rotations.  Its trace exposes exact counts for every
asymptotically relevant event.

`SyntheticTensor` stores a `(d-1)`-dimensional tensor in explicit row-major
layout, and `synthetic_tensor_fft_normalized` applies the one-dimensional kernel
along every axis.  Axis lines are exposed and restored by recursive stable transpositions made from
sequential scans.  The trace verifies the exact bound
`N(3 log2 N + 2d)` on transposition moves, while contiguous line copies and
transform work are charged separately.  No strided random-access gather is
counted as a constant-time tape operation.

## Synthetic convolution layer

`synthetic_tensor_convolution_normalized` realizes Proposition 3.4 as five
auditable phases: two forward tensor transforms, pointwise Lemma 2.5 products, an
adjoint-sign tensor transform, and Lemma 2.2 scaling/projection.  Each phase owns
its own counters.  The pointwise trace distinguishes the logical `4T/r` product
budget from actual backend calls, which may be lower when a packed operand is
zero.

This module exposes the eventual recursive multiplication boundary in its
Section 3 context.  The multitape-transpose and fast-scaling dependencies are
executable.  Proposition 3.5, Bluestein, the published Gaussian maps, and a
reduced Section-5 reconstruction are also present.  A guarded finite dispatcher
now passes the multiplication backend back into Section 5 and accepts one
strictly smaller child in the recorded witness.  A uniform parameter family,
role-aware production routing, and the consolidated recurrence remain open;
see [`FINITE_RECURSIVE_WITNESS.md`](FINITE_RECURSIVE_WITNESS.md).

## Residual-certified Gaussian inverse

The new normalized inverse has a deliberately split architecture:

```text
exact parameters and certified Gaussian entries
                    |
                    v
     sparse circular band N_w = B + U V^T
                    |
          untrusted candidate generator
        band LU -> 2w core -> Woodbury update
                    |
                    v
 exact/directed residual against N_w + analytic tail
                    |
          accept only if radius <= budget
```

`B` is stored as an ordinary width-`w` band.  Only the first and last `w`
boundary rows wrap, giving a rank-at-most-`2w` correction.  The Python path
stores exactly `s(2w+1)` circular entries and the C++ verifier scans only the
retained sparse rows.  The dense Arb matrix belongs solely to the independent
validation oracle.

The C++ checker uses integer units: entries, candidate norms, and final radii
are at scale `2^-p`; raw retained residuals are at scale `2^-2p`.  Candidate
provenance is irrelevant to acceptance.  The Python checker uses outward Arb
balls and exact rational/dyadic upper endpoints for the same theorem.
