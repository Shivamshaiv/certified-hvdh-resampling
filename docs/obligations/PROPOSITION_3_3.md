# Proposition 3.3: Multidimensional Synthetic FFT

## Scope

Let

```text
R = C[y]/(y^r + 1),
N = t_1 ... t_m,
G_(t_1,...,t_m) = G_(t_1) tensor ... tensor G_(t_m),
```

where `r >= 2` is a power of two and every `t_i` is a power-of-two divisor of
`2r` with `t_i >= 2`.  In the paper, `m = d-1`, `r = t_d`, and `N = T/r`.

The implementation consists of:

- [`SyntheticTensor`](../../include/pnm/synthetic_tensor.hpp), a dense row-major
  tensor whose entries lie in `R~_o`;
- `synthetic_tensor_fft_normalized`, which applies the Lemma 3.2 kernel to every
  slice along every axis; and
- `SyntheticTensorFftTrace`, which records all transform calls and all explicit
  gather/scatter operations.

Current status:

- functional refinement of the tensor-product map: implemented;
- error certificate `epsilon <= sum_i log2(t_i) = log2(N)`: implemented;
- exact RAM-level structural counts: implemented;
- multitape data-rearrangement constant and implementation: pending.

## Layout

The flat storage order is lexicographic/row-major: the last axis is contiguous.
For axis `i`, define

```text
stride = product of extents after i,
block  = t_i * stride.
```

For every outer block and every `inner < stride`, the implementation gathers the
slice

```text
base + inner,
base + stride + inner,
...,
base + (t_i - 1) stride + inner,
```

applies `synthetic_fft_normalized`, and scatters the transformed slice to the same
locations.  Thus no tensor-layout step is implicit in the C++ implementation.

The current gather uses ordinary indexed C++ vector reads.  This is correct on the
RAM machine, but it is **not yet** the final multitape refinement.  The paper
charges fast matrix transpositions for these rearrangements.  A proof-complete
version must either implement the corresponding sequential transposition network
or prove an explicit multitape simulation of this access schedule with the same
`O(N r p log N)` bound.  Until then, the complexity status remains `partial`.

## Correctness

For axis `i`, holding all other indices fixed produces one vector in `R^(t_i)`.
Applying the one-dimensional kernel to every such slice realizes

```text
B_i = I tensor ... tensor G_(t_i) tensor ... tensor I.
```

The axis loop executes `B_1, ..., B_m` in order.  Tensor-factor maps commute, and

```text
B_m ... B_1 = G_(t_1) tensor ... tensor G_(t_m).
```

The same argument applies to the adjoint-sign transforms when `inverse=true`.
Gathering and scattering preserve the row-major coordinate represented by each
entry, so the implementation refines the desired tensor product.

## Error bound

Lemma 3.2 supplies a numerical approximation for axis `i` with error at most
`log2(t_i)` ULP and operator norm at most one.  The slice-wise extension has the
same error under the tensor supremum norm.  Composing the axis maps therefore
gives

```text
epsilon <= sum_i log2(t_i) = log2(N).
```

`SyntheticTensorFftTrace::error_bound` stores this exact integer.  Tests compare
the output to a direct multidimensional oracle that evaluates

```text
(1/N) sum_k y^(-2r sum_i(j_i k_i/t_i)) u_k
```

(or the positive-exponent adjoint) using only exact signed coefficient
permutations.

## Exact structural counts

Put

```text
L = sum_i log2(t_i) = log2(N),
m = number of axes.
```

The trace verifies:

```text
one-dimensional transform calls = sum_i N/t_i
initial tensor ring copies       = N
gathered ring copies             = m N
scattered ring moves             = m N
butterflies                      = (N/2) L
ring half-add/sub operations     = N L
complex-coordinate half rounds  = N r L
twiddle rotations               = (N/2) L
twiddle coefficient moves       = (N r/2) L
interleaved ring moves           = N L
asymptotically large products    = 0
```

These are identities for the code, not sampled estimates.

## Complexity consequence

Ignoring the still-open multitape layout refinement, the one-dimensional kernels
perform `O(N r p L)` bit work.  Since `N r = T` in Proposition 3.3 and
`L = log2(T/r) < log2(T)`, this is

```text
O(T p log T).
```

The target rearrangement proof contributes another `O(N r p log N)`, also within
`O(T p log T)`.  Absolute coefficients for coordinate arithmetic, element copying,
allocation, and matrix transposition must be instantiated before this obligation
can be marked complexity-`complete`.

## Tests

The deterministic suite covers shapes

```text
2x2, 2x4, 4x2, and 2x2x2
```

in both exponent directions.  For randomized fixed-point inputs it checks:

- every output against the direct exact multidimensional transform;
- the `log2(N)` ULP error bound coefficient by coefficient;
- every structural-count identity above;
- the absence of hidden integer multiplications; and
- preservation of the coordinate unit-disc invariant.

It also rejects empty rank, value-count mismatches, incompatible ring elements,
unit extents, non-power-of-two extents, and extents larger than `2r`.
