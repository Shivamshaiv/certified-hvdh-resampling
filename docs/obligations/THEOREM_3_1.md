# Theorem 3.1: power-of-two multidimensional complex DFT

The transform is reduced **all at once** to one multidimensional convolution by
Bluestein's identity.  For a tensor index `j`, the code computes

```text
a_j = exp(pi i sum_l j_l^2/t_l)
    = exp(2 pi i eta_j/(2r)),
eta_j = sum_l (r/t_l) j_l^2 mod 2r.
```

Modular squaring and multiplication use overflow-free double-and-add arithmetic,
with every step counted.  The executable map is

```text
F(u) = conjugate(a) * M_C(a, conjugate(a)*u).
```

The inverse-sign transform is obtained by exact conjugation before and after the
forward map.  Root generation contributes `<2` ULPs, pre-multiplication `<4`,
and the two final multiplication/error-propagation steps add ten ULPs to the
Proposition 3.5 operator error.  The code verifies both

```text
epsilon < 3T log2(T) + 2T + 25
```

and, using `T>4`, the theorem's published simplification

```text
epsilon < 8T log2(T).
```

The single convolution preserves the `4T/r` recursive-product budget and `3rp`
operand cap.  Tests compare both transform signs with a direct multidimensional
complex DFT oracle.
