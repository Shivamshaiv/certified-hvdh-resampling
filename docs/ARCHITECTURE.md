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
   | exactly/up to four backend multiplications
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

## Future transform layer

The transform code will operate on explicit tensor descriptors:

```text
shape, strides, logical dimension order, coefficient ring, precision
```

A view may describe a permutation, but an operation that requires physically
contiguous slices must invoke a charged transposition/rearrangement primitive.
This prevents a C++ random-access implementation from hiding data-motion costs
that matter in the multitape-Turing proof.
