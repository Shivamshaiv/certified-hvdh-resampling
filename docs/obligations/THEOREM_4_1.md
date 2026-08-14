# Theorem 4.1: multidimensional Gaussian resampling

`GaussianTensorResampler` applies Proposition 4.7 independently along each
axis.  For source shape \((s_1,\ldots,s_d)\), target shape
\((t_1,\ldots,t_d)\), and \(T=\prod_i t_i\), it implements

\[
 F_{s_1,\ldots,s_d}=2^{2d\alpha^2}B
 F_{t_1,\ldots,t_d}A
\]

with executable error certificates

\[
 \varepsilon(\widetilde A),\varepsilon(\widetilde B)<dp^2.
\]

To expose a non-contiguous axis, every tensor entry is labelled by its new
row-major position and passed through an in-repository stable merge sort.  The
axis is restored by the inverse labelled sort after each one-dimensional map.
Thus tensorization does not assume unit-cost RAM transposition.  The trace
verifies an explicit
\(8dT(\lceil\log_2T\rceil+3)\) move envelope, while the one-dimensional
traces separately charge Gaussian strip scans and modular permutations.

The regression suite exercises the complete identity on source shape
\(3\times5\), target shape \(8\times8\), \(p=104\), and \(\alpha=4\), using
the actual Section 3 transform and the certified recovery factor \(2^{64}\).
