# Proposition 4.7: one-dimensional Gaussian resampling

For integers \(2\le s<t<2^p\), \(\gcd(s,t)=1\), and
\(\alpha^4(t-s)>ps\), `GaussianResampler1D` implements the paper's maps

\[
 A=S/2,\qquad B=P_s^{-1}D_0J_0CP_t,
 \qquad F_s=2^{2\alpha^2}BF_tA.
\]

The implementation uses the literal constants from the proof:

* \(m_S=\lceil\sqrt p\rceil\alpha\) for the truncated strip of \(S/2\);
* \(m_E=\min\{m:(2\alpha m)^2\ge p\}\) for the truncated off-diagonal
  operator \(E\);
* \(n=\lceil ps/(\alpha^2(t-s))\rceil\) terms in
  \(J_0=(I-E+E^2-\cdots)/2\);
* \(D_0=D/2^{2\alpha^2-2}\).

Every Gaussian coefficient is produced by the certified Lemma 2.13/2.14
kernel.  The centered residues
\(\beta_\ell=(t\ell/s)-[t\ell/s]\) are represented exactly as signed integer
numerators over \(s\), so no floating-point argument reduction occurs.

The permutations \(P_t\) and \(P_s^{-1}\) are executed by label-and-merge-sort,
matching the multitape proof.  Sparse strip accesses maintain an explicit tape
cursor and verify a linear-in-strip-width head-movement bound.  Traces record
all weights, products, coordinate additions, merge comparisons/moves, Gaussian
kernel maxima, and the analytic tail certificates.  The emitted map bounds are

\[
 \varepsilon(\widetilde A)<p^2,
 \qquad \varepsilon(\widetilde B)<p^2.
\]
