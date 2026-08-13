# Code-Level Audit of Lemma 2.5

This note audits
`SyntheticRingElement::multiply_normalized_kronecker`.  It establishes the
mathematical result and the asymptotic shape

```text
4 M(3rp) + O(rp)
```

for this module.  Extraction of the integer hidden in the final `O(rp)` is still a
separate ledger task.

## 1. Representation

Let

```text
R = C[y]/(y^r + 1),
r >= 2 a power of two,
r < 2^(p-1).
```

The inputs are represented as

```text
u_j = 2^-p (a_j + i b_j),
v_j = 2^-p (c_j + i d_j),       0 <= j < r,
```

where `a_j,b_j,c_j,d_j` are signed integers.  The paper's unit-disc precondition
implies that each coordinate magnitude is at most `2^p`; the packer checks this
coordinate bound exactly.

Set `B=2^(3p)`.  The implementation forms the signed integers

```text
A = sum_j a_j B^j,    B1 = sum_j b_j B^j,
C = sum_j c_j B^j,    D  = sum_j d_j B^j.
```

The local name `slot_bits` is `3p`; the trace names the operands `U0,U1,V0,V1`.

## 2. Packing is exact

Positive and negative coefficients are first placed into two separate limb arrays.
Coefficient `j` occupies the bit interval beginning at `3pj` and has at most `p+1`
bits.  Adjacent intervals are therefore disjoint.  Bitwise placement into each
array is exact, and one signed subtraction produces the desired polynomial
evaluation.

This design is important.  Repeatedly evaluating by Horner's rule with an
arbitrary-precision left shift would move an ever-growing integer `r` times and
could make a careless implementation quadratic in `r`.  The current code writes
each source limb a constant number of times.

The highest possible occupied bit is below

```text
3p(r-1) + (p+1) <= 3rp,
```

so each packed operand has at most `3rp` bits.  `KroneckerTrace` checks the actual
bit lengths against this bound before any backend multiplication.

## 3. The four products encode ordinary polynomial products

The backend computes

```text
AC, B1D, AD, B1C.
```

Consider a coefficient of an ordinary polynomial product, for example

```text
q_k = sum_{i+j=k} a_i c_j.
```

There are at most `r` summands, each of absolute value at most `2^(2p)`.  Hence

```text
|q_k| <= r 2^(2p) < 2^(3p-1) = B/2.
```

Therefore every product has a unique balanced base-`B` expansion with digits in
`(-B/2,B/2)`, and those digits are exactly the ordinary polynomial coefficients.
No carries can make two different coefficient sequences represent the same packed
integer under this bound.

## 4. Balanced unpacking is exact

`unpack_balanced_coefficients` reads one immutable `3p`-bit window at a time.  If
the ordinary nonnegative radix digit plus the incoming carry is below `B/2`, that
value is the balanced digit and the outgoing carry is zero.  Otherwise the balanced
digit is the value minus `B` and the outgoing carry is one.

For a negative packed integer, the routine unpacks its magnitude and negates every
balanced digit.  Uniqueness of the balanced expansion shows that this is the
balanced expansion of the original signed integer.

After `2r-1` coefficients, a nonzero carry or any remaining high bit is rejected.
Thus a violated coefficient-size proof cannot silently corrupt the result.

## 5. Negacyclic reduction and complex multiplication

For an ordinary product polynomial `Q` of degree at most `2r-2`, reduction modulo
`y^r+1` sends

```text
Q_k y^k + Q_(k+r) y^(k+r)
    -> (Q_k - Q_(k+r)) y^k.
```

The implementation applies exactly this subtraction.  It then forms

```text
W_real = (A C - B1 D) mod (y^r+1),
W_imag = (A D + B1 C) mod (y^r+1).
```

Consequently

```text
2^(2p) u v = W_real + i W_imag
```

inside `R`.

## 6. Normalization and rounding

The desired exact value is `w=uv/r`.  If `e_k+i f_k` is the corresponding integer
coefficient of `W_real+iW_imag`, then

```text
w_k = (e_k+i f_k)/(2^(2p) r).
```

An output fixed-point coefficient has the form

```text
2^-p ( rho0(e_k/(2^p r)) + i rho0(f_k/(2^p r)) ).
```

Because `r` is a power of two, division by `2^p r` is a right shift by
`p+log2(r)`.  `SignedBigInt::truncate_right` shifts the magnitude while preserving
the sign, which is precisely truncation toward zero.  The returned value is
therefore exactly `rho(uv/r)`, not merely a numerical approximation to the intended
rounding algorithm.

Under the paper's input preconditions, `||uv/r|| <= 1`.  Componentwise truncation
toward zero cannot increase the Euclidean magnitude, so the returned coefficients
remain in the closed unit disk.  The complex rounding error is less than
`sqrt(2)` ULPs, hence strictly less than `2` ULPs as required.

## 7. Cost audit

Let one limb contain 32 fixed bits.

- Splitting real and imaginary coordinates copies `O(rp)` bits.
- Direct-slot packing reads and writes each coefficient limb a constant number of
  times and performs one subtraction on `O(rp)`-bit integers: `O(rp)`.
- There are at most four backend calls, each on operands of at most `3rp` bits:
  at most `4 M(3rp)`.
- Each of four products yields `2r-1` windows of `3p` bits.  Window extraction,
  comparison with `B/2`, carry handling, and balanced subtraction use `O(p)` work
  per window: `O(rp)` total.
- Negacyclic reduction, complex combination, and power-of-two scaling process
  `r` coefficients of `O(p)` bits: `O(rp)`.

Thus the implemented structure has cost

```text
4 M(3rp) + O(rp).
```

The remaining work for a fully explicit certificate is mechanical but nontrivial:
replace each `O(rp)` statement above by an integer coefficient that includes vector
allocation, initialization, limb reads/writes, carry propagation, and signed
subtraction.  That constant will feed the final Section 5 recurrence automatically.

## 8. Tests and nonclaims

The C++ test suite compares this routine with an independent naïve negacyclic
convolution for deterministic and randomized small rings.  The tests also assert
the four-product count in a nondegenerate case and verify the `3rp` trace bound.

Tests are evidence against implementation bugs; the argument above is the reason
the routine computes the specified map.  This module alone does not establish the
full integer-multiplication theorem.
