# Proposition 3.3: multidimensional synthetic transform

The tensor transform uses no uncharged strided gather/scatter.  For an axis of
length `t`, each contiguous row-major `t x stride` block is converted to a
line-major stream by `transpose_rows_to_columns`.  The implementation recursively
splits the row tape into equal contiguous halves and merges them by sequential
column scans.  It then applies Lemma 3.2 to contiguous lines and restores the
original layout with the inverse stable transposition.

For a block containing `m=t*stride` ring elements, the executable recurrences are

```text
F(t,m) = 2 F(t/2,m/2) + m,   F(1,m/t)=m/t,
I(t,m) = 2 I(t/2,m/2) + 2m,  I(1,m/t)=m/t.
```

Thus

```text
F(t,m) = m(1 + log2 t),
I(t,m) = m(1 + 2 log2 t).
```

Across a tensor of `N` points and axes `t_1,...,t_d`, the exact transposition
counter is bounded by

```text
N (3 sum_i log2(t_i) + 2d) = N (3 log2 N + 2d).
```

The code computes this bound with checked integer arithmetic and rejects the
transform if the measured sequential-move count exceeds it.  Line extraction and
reinsertion each add exactly `dN` ring-element copies/moves and are separately
reported.  This refines the C++ vector execution to sequential tape scans rather
than treating random access as free.

The arithmetic portion is unchanged: the sum of one-dimensional error bounds is
`sum_i log2(t_i)=log2 N` ULPs, and the butterfly/twiddle counters remain exact.
