# Project Status

## Claim level

**M0 foundation complete; M1 Section 3 path in progress.**  The repository does
not yet contain a complete Harvey--van der Hoeven multiplier, and no benchmark
result from the current schoolbook CLI is evidence for an `O(n log n)`
implementation.  Lemma 3.2 and the functional maps of Propositions 3.3--3.4 are
now executable, while their remaining multitape/layout and fast-scaling
obligations stay open.

## Completed or substantially implemented

| Paper component | Code | Functional status | Complexity status |
|---|---|---:|---:|
| Fixed-grid representation and round-toward-zero | `FixedComplex`, `SignedBigInt` | tested | basic limb scan audited |
| Lemma 2.1, half addition/subtraction | `FixedComplex::half_add_round` | tested | audited |
| Lemma 2.2, scale and project | `FixedComplex::scale_and_project` | tested reference implementation | **pending fast sqrt/division audit** |
| Lemma 2.4, multiplication in `C` | `FixedComplex::multiply_round` | tested | backend-parametric |
| Lemma 2.5, multiplication in `C[y]/(y^r+1)` | `SyntheticRingElement::multiply_normalized_kronecker` | randomized against a naïve negacyclic oracle | at most four `M(3rp)` calls certified; linear-work coefficient pending |
| Lemma 3.2, one-dimensional synthetic FFT | `synthetic_fft_normalized` | randomized against a direct exact transform for both signs | exact operation counts and `O(trp log t)` structure; absolute bit constants pending |
| Proposition 3.3, multidimensional synthetic FFT | `synthetic_tensor_fft_normalized` | randomized against a direct multidimensional oracle | transform counts audited; multitape transpose/refinement pending |
| Proposition 3.4, normalized convolution over `R` | `synthetic_tensor_convolution_normalized` | randomized against direct cyclic/negacyclic convolution | `4T/r` product budget and error certificate audited; inherits layout/scaling blockers |
| Section 5 baseline contraction | `PaperConstants::verify_baseline` | exact certificate | audited |
| Self-contained base multiplication | `SchoolbookBackend` | randomized | `O(n^2)` base case only |

## Major blockers

- Multiplication-time integer division and square root for Lemma 2.2.
- Certified complex exponential kernels from Lemmas 2.12--2.14.
- A sequential fast-transposition implementation/refinement for Proposition 3.3;
  the current indexed gather/scatter is correct but only RAM-level audited.
- Proposition 3.5's transfer from synthetic-ring convolution to complex
  convolution, including certified chirp factors.
- Bluestein reduction and convolution error propagation for Theorem 3.1.
- Gaussian resampling maps and stable inverse from Section 4.
- Explicit prime-selection implementation and finite thresholds for Lemma 5.1.
- End-to-end Section 5 parameter selection, convolution, reconstruction, and
  recursive backend dispatch.
- A completed code-level recurrence with every `O(1)` and `O(n log n)` constant
  instantiated.

The authoritative, machine-readable list is
[`proof/obligations.json`](../proof/obligations.json).
