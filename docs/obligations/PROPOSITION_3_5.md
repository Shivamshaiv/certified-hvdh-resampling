# Proposition 3.5: normalized convolution over C

Let `r=t_d`, `zeta=exp(pi i/r)`, and

```text
S(w_0,...,w_{r-1}) = sum_j zeta^j w_j y^j.
```

The implementation applies this map independently to every prefix coordinate,
uses the Proposition 3.4 convolution in `C[y]/(y^r+1)`, and applies the inverse
twist with `zeta^{-j}`.  Thus it executes the ring identity

```text
M_C(u,v) = U(M_R(Tu,Tv)).
```

The root table has error `<2` ULPs and each fixed-complex product adds `<2`, so
both forward and inverse twists have error `<4`.  The generated output bound is
therefore the Proposition 3.4 bound plus twelve ULPs, and the code verifies

```text
epsilon < 3 T log2(T) + 2T + 15.
```

Only Proposition 3.4 pointwise Kronecker products are charged to the recursive
budget.  The trace preserves the exact bounds

```text
recursive calls <= 4T/r,
operand size     <= 3rp bits.
```

Randomized tests compare the complete multidimensional map with a separate
direct cyclic-convolution oracle.
