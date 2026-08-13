# Project Status

## Claim level

**M0: arithmetic and proof harness.**  The repository does not yet contain a
complete Harvey--van der Hoeven multiplier, and no benchmark result from the
current schoolbook CLI is evidence for an `O(n log n)` implementation.

## Completed or substantially implemented

| Paper component | Code | Functional status | Complexity status |
|---|---|---:|---:|
| Fixed-grid representation and round-toward-zero | `FixedComplex`, `SignedBigInt` | tested | basic limb scan audited |
| Lemma 2.1, half addition/subtraction | `FixedComplex::half_add_round` | tested | audited |
| Lemma 2.2, scale and project | `FixedComplex::scale_and_project` | tested reference implementation | **pending fast sqrt/division audit** |
| Lemma 2.4, multiplication in `C` | `FixedComplex::multiply_round` | tested | backend-parametric |
| Lemma 2.5, multiplication in `C[y]/(y^r+1)` | `SyntheticRingElement::multiply_normalized_kronecker` | randomized against a naïve negacyclic oracle | packing/unpacking structured as `O(rp)`; written proof pending |
| Section 5 baseline contraction | `PaperConstants::verify_baseline` | exact certificate | audited |
| Self-contained base multiplication | `SchoolbookBackend` | randomized | `O(n^2)` base case only |

## Major blockers

- Multiplication-time integer division and square root for Lemma 2.2.
- Certified complex exponential kernels from Lemmas 2.12--2.14.
- Tensor layouts and explicit data-transposition costs.
- Synthetic FFTs and Nussbaumer transforms from Section 3.
- Bluestein reduction and convolution error propagation.
- Gaussian resampling maps and stable inverse from Section 4.
- Explicit prime-selection implementation and finite thresholds for Lemma 5.1.
- End-to-end Section 5 parameter selection, convolution, reconstruction, and
  recursive backend dispatch.
- A completed code-level recurrence with every `O(1)` and `O(n log n)` constant
  instantiated.

The authoritative, machine-readable list is
[`proof/obligations.json`](../proof/obligations.json).
