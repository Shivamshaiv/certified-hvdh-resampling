# Novelty audit: residual-certified banded--Woodbury Gaussian resampling

**Audit cutoff:** 2026-08-14
**Candidate audited:** a finite-parameter implementation of the normalized
Harvey--van der Hoeven (HvH) Gaussian-resampling inverse in which a
circular-banded LU/Woodbury computation supplies an untrusted approximate
solution, while outward-rounded interval arithmetic certifies the residual for
the full (untruncated) resampling operator.  The follow-up audit also covers the
HvH-specific proof that the ordinary band and Woodbury core are uniformly
strictly row diagonally dominant, hence admit exact no-pivot LU and textbook
finite-precision stability bounds.
**Audit status:** `KNOWN` for statements about cited prior art; `PROVED` only for
mathematical statements proved in this repository; `COMPUTATIONALLY VERIFIED`
only for finite runs recorded by the implementation; all priority conclusions
below are an evidence-based literature assessment, not a proof of priority.

## Executive verdict

**CONDITIONAL GO** for a narrowly titled software/research-note release.

The inspected primary sources contain all of the following ingredients
separately:

- the HvH normalized Gaussian-resampling matrix, its inverse-norm bound, a
  rigorous Neumann implementation, and an explicit proposal to replace it by
  banded LU;
- Gaussian-gridding NUFFT algorithms with analytic approximation-error bounds;
- cyclic/periodic banded solvers based on low-rank corrections and the
  Sherman--Morrison--Woodbury identity;
- interval and residual-based verification of dense, sparse, least-squares, and
  banded linear systems;
- rigorous interval-FFT integer multiplication; and
- optimized Nussbaumer polynomial-multiplication artifacts.

Accordingly, none of those individual ingredients is new.  The narrower
combination was **not located** in the sources inspected: the particular HvH
normalization \(N=I+E\), a proved circular-band tail bound against the full
infinite periodic Gaussian operator, an untrusted banded LU plus low-rank corner
correction, and an outward-rounded residual acceptance test producing a
finite-parameter certificate.  This is a plausible, useful contribution in
algorithm engineering and rigorous numerics.  Absence from this audit is not
evidence sufficient to call it “the first in the world.”

The strengthening developed after the initial audit changes one important
conclusion.  It proves that, for the repository's *specific boundary-row
Woodbury split*, exact no-pivot elimination cannot break down and both systems
have explicit dimension-independent condition-number bounds.  Standard
Wilkinson--Higham analysis then yields a model-level working-precision theorem
of the form (P=p+O(\log s+\log p)).  It is therefore defensible to say that the
work resolves the **algebraic-breakdown and textbook-model conditioning
subproblem** behind HvH \S4.4.2.

It remains indefensible to say without qualification that the work resolves all
of \S4.4.2 or Harvey's printed LU-stability problem.  The current theorem is for
the ordinary-band-plus-boundary-Woodbury realization, not a direct finite-
precision factorization of the full dense (N); and the source-level fixed-point/
ball guard coefficient, rounded construction of the core, and end-to-end
resampling error budget remain open.  Independently, the directed residual
still makes every accepted finite result rigorous even if the candidate
computation is unexpectedly inaccurate.

## Precise candidate and proof boundary

For the normalized HvH resampling system write

\[
N=I+E,\qquad \theta=t/s-1,
\]

under the published regime \(\alpha^2\theta\geq 1\).  HvH Lemma 4.6 supplies

\[
\lVert E\rVert_\infty < q
  :=2.01\exp(-\pi\alpha^2\theta/2)<1,
\qquad
\lVert N^{-1}\rVert_\infty\leq(1-q)^{-1}.
\]

Let \(E_w\) retain a circular band and let \(N_w=I+E_w\).  The repository
derivation bounds the omitted rows by an explicit \(\Delta_w\).  An untrusted
midpoint banded-LU/Woodbury computation returns \(\widehat x\).  Directed-ball
evaluation establishes

\[
\rho\;\geq\;
 \lVert y-N_w\widehat x\rVert_\infty
 +\Delta_w\lVert\widehat x\rVert_\infty,
\]

and therefore

\[
\lVert\widehat x-N^{-1}y\rVert_\infty
\leq \frac{\rho}{1-q}.
\]

The certificate relies on the proved tail bound, directed rounding, and the
published inverse bound.  It does not rely on backward stability of the
candidate solver.  This separation is the main technically defensible point.

### Follow-up strengthening: strict diagonal dominance of both solves

Assume \(2w<s\), and split the retained circular band using its boundary rows:

\[
N_w=B+UV^T,
\qquad \lVert U\rVert_\infty=1,
\qquad \lVert V^T\rVert_\infty<q.
\]

Here \(B\) is the ordinary (non-wrapping) band.  Since its diagonal is one and
its off-diagonal row sums are less than \(q\), \(B\) is strictly row diagonally
dominant and

\[
 \lVert B^{-1}\rVert_\infty\leq\frac1{1-q},
 \qquad
 \kappa_\infty(B)\leq\frac{1+q}{1-q}.
\]

For the rank-\(2w\) Woodbury core set

\[
 K=V^TB^{-1}U,\qquad H=I+K.
\]

Then

\[
 \lVert K\rVert_\infty\leq r:=\frac q{1-q}<1,
 \qquad
 \lVert H^{-1}\rVert_\infty\leq\frac1{1-r}
 =\frac{1-q}{1-2q},
 \qquad
 \kappa_\infty(H)\leq\frac1{1-2q}.
\]

The last condition-number bound uses

\[
 \lVert H\rVert_\infty\leq1+r=\frac1{1-q}.
\]

Moreover, row \(i\) of \(H\) has

\[
 |1+K_{ii}|-\sum_{j\ne i}|K_{ij}|
 \geq1-\sum_j|K_{ij}|\geq1-r>0.
\]

Thus both \(B\) and \(H\) are strictly row diagonally dominant over
\(\mathbb C\).  Their leading principal submatrices inherit that property, so
their exact no-pivot LU factorizations exist.  At the endpoint

\[
q\leq q_*=2.01e^{-\pi/2}\approx0.417838,
\]

the displayed condition-number bounds are below \(2.44\) for \(B\) and \(6.09\)
for \(H\).  These are dimension-independent constants.  This argument is
PROVED in Proposition 5.1 of the repository manuscript, subject to its stated
positive-weight, collision-free-band and boundary-factorization hypotheses.

The exact LU-existence statement is classical once diagonal dominance is
known.  Wilkinson/Wendroff and Higham supply the no-pivot and growth-factor
bounds; Varah supplies the inverse-norm inequality.  The plausible new point is
the HvH-specific deduction that the *particular Woodbury core* also inherits a
uniform strict-dominance margin.  No matching deduction was located in the
HvH, NUFFT or structured-solver sources inspected.

Higham's Theorems 9.3, 9.4 and 9.9, equation (9.17), and the banded refinements
in \S9.5 imply polynomial rather than exponential rounding loss.  Combined
with the bounds above and \(w=O(1+\sqrt p/\alpha)\), the manuscript derives the
model-level existential statement

\[
 P=p+O(\log s+\log p)
\]

for a \(2^{-p}\)-scale residual in standard correctly rounded radix-two
arithmetic.  This is materially stronger than a purely a posteriori success
claim.  It is not yet an explicit guard constant for the actual Arb/fixed-point
source.

What is **not** presently established:

- an explicit source-level guard-bit coefficient covering rounded Gaussian
  entries, band factorization, triangular solves, formation/factorization of
  \(H\), Woodbury correction and directed residual evaluation;
- a proof that the midpoint implementation cannot round a nonzero exact pivot
  to zero at one fixed, explicitly stated precision (the adaptive/retry path
  remains the operational safeguard);
- the same diagonal-dominance conclusion for an arbitrary low-rank
  factorization, for collided bands \(2w\geq s\), or outside \(q<1/2\);
- an end-to-end \(O(n\log n)\) integer multiplier on ordinary hardware; or
- backend-independent verification when both producer and checker use Arb
  through the same `python-flint` bindings.

The Python candidate path now stores exactly \(s(2w+1)\) retained entries,
uses band dictionaries plus a rank-\(2w\) core, and scans only those sparse rows
for its residual.  The previously recorded dense-layout objection is therefore
closed for that path.  Dense matrices remain deliberately present only in the
separately coded finite validator/oracle.  The reported adversarial validation
record is 90 accepted and independently cross-checked cases out of 90; this is
COMPUTATIONALLY VERIFIED, not evidence of a uniform theorem.

A second finite audit crosses the language and arithmetic boundary: the
dependency-free C++ implementation emits exact records and basis-probes its
private coefficient table, while a separately coded 384-bit Arb program
reconstructs the full operator.  The fixed release grid passes 4/4 cases and
86/86 coefficient checks, including the even-\(s\) tie convention and Woodbury
ranks zero through six.  This is stronger implementation evidence than two Arb
paths alone, but it remains finite testing rather than a source-semantics proof.

## Novelty decomposition

| Component | Current assessment | Decisive prior art or reason |
|---|---|---|
| HvH Gaussian-resampling construction | `KNOWN`, not new | HvH Theorems 4.1--4.2 and Proposition 4.7. |
| Normalization \(N=I+E\) and inverse bound | `KNOWN`, not new | HvH Lemma 4.6. |
| Replacing the Neumann inverse by banded LU | `KNOWN proposal`, not new | HvH \S4.4.2; Harvey CTAC 2020 slides 36--37 and 44. |
| Exact no-pivot LU and growth factor at most two for complex row-SDD matrices | KNOWN, not new | Wilkinson/Wendroff as synthesized in Higham, Theorem 9.9. |
| Inverse-norm bound from a strict row-dominance margin | KNOWN, not new | Varah (1975), main infinity-norm inequality. |
| Conditioning/stability analysis for low-rank SMW updates | KNOWN and active, not new | Yip (1986); Ma--Boutsikas--Ghadiri--Drineas (2025), Theorems 2 and 6; Hashemi--Nakatsukasa (2025/2026). |
| Gaussian gridding/deconvolution | `KNOWN`, not new | Dutt--Rokhlin Algorithms 1--2; HvH \S4.4.3. |
| Low-rank correction for a cyclic banded matrix | `KNOWN`, not new | Periodic/cyclic banded Sherman--Morrison--Woodbury literature listed in the matrix. |
| A posteriori residual verification of a linear solve | `KNOWN`, not new | Rump, Acta Numerica 2010, Algorithm 10.7 and Theorem 10.8. |
| Self-verifying banded LU solver | `KNOWN`, not new | Hölbig--Krämer--Diverio, ParCo 2003/2004. |
| Rigorous interval FFT multiplication | `KNOWN`, not new | Steinke--Sainudiin (2010); Gong et al. (2022). |
| Optimized Nussbaumer implementation/artifact | `KNOWN`, not new | Hwang--Kim--Seo, TCHES 2025 artifact; older `zn_poly` tuning code. |
| For the specific HvH boundary-row split, both the ordinary band \(B\) and Woodbury core \(H\) are uniformly row-SDD with explicit inverse/condition bounds | PROVED in repository Proposition 5.1; no matching inspected source | Plausible narrow mathematical observation.  It specializes classical norm and SDD theorems; it is not a new general LU theorem. |
| Exact no-pivot existence for that \(B,H\), plus model-level \(P=p+O(\log s+\log p)\) working precision | PROVED at textbook floating-model level; source-level coefficient open | A limited resolution of the algebraic and model-level stability subproblem in HvH \S4.4.2, not the complete source/error analysis. |
| Explicit tail from the HvH Gaussian entries sufficient to certify the *full* operator after a banded candidate solve | `PROVED` in the repository derivation; no matching inspected source | Plausible narrow contribution.  It is a specialization/application, not a new generic residual theorem. |
| HvH-specific banded/Woodbury candidate treated as untrusted and accepted only by a directed-ball full-operator residual | No matching inspected source | Plausible narrow integration novelty, subject to wider expert/database search. |
| Sparse finite-parameter certificate artifact with a separately coded checker | COMPUTATIONALLY VERIFIED on the reported 90/90 grid; no matching inspected source | Stores \(s(2w+1)\) retained entries and scans sparse residual rows.  “Independent” must still be qualified while the arithmetic backend is shared. |

## Strongest counterevidence to broad priority claims

### HvH already proposed the fast numerical route

HvH \S4.4.2 explicitly discusses LU factorization as an alternative to the
rigorous Neumann construction, predicts cheaper preprocessing and per-right-hand-
side costs, and says that the error analysis would be intricate.  Harvey's
CTAC 2020 slides go further: slides 36--37 report the expected banded-LU
behavior and unsuccessful attempts at a proof; slide 44 lists a rigorous proof
of good numerical behavior as an open problem.  Thus “we discovered the LU
acceleration” is false.  An unqualified “we solve Harvey's open problem” remains
misleading; the qualified statement now supportable is that Proposition 5.1 and
the model-level guard corollary resolve the exact-breakdown and uniform-
conditioning subproblem for one explicit boundary-Woodbury realization.

### Public Gaussian-resampling code exists

The public `mackeper/integer-multiplication` repository contains
`src/gaussian_resampling.cpp`.  At the audited master commit it uses ordinary
complex floating point, a hard-coded truncation parameter, and dense matrix
storage; it is not a certified implementation.  It nevertheless defeats any
claim to be the first public code touching HvH Gaussian resampling.

### Verification and structure are mature fields

Rump's verification framework validates a computed approximation using interval
residual/inclusion techniques.  Hölbig--Krämer--Diverio specifically implement a
self-verifying solver for banded systems using an approximate LU factorization.
There is also extensive cyclic-banded/periodic low-rank-correction literature.
The generic statement “banded LU plus Woodbury plus interval residual” should
not be presented as a new numerical-analysis paradigm.

Classical diagonal-dominance theory is equally decisive.  Wilkinson and
Wendroff already prove no-pivot existence and growth at most two for complex
row- or column-diagonally-dominant matrices; Varah gives the inverse bound from
the dominance margin.  George--Ikramov even prove bounded-growth no-pivot
elimination for the *inverse* of a diagonally dominant matrix.  These results do
not contain the HvH boundary-core observation, but they mean that almost all of
its numerical-linear-algebra machinery is an application of known theorems.

Finally, Woodbury conditioning alone must not be equated with automatic
backward stability.  Yip (1986) gives conditional stability results; Ma et al.
(2025) derive forward/backward error bounds for approximate inverses; and
Hashemi--Nakatsukasa (2025/2026) exhibit instability for direct
Sherman--Morrison solves and analyze iterative refinement.  The HvH update is
small and the repository bounds every relevant infinity norm, so those papers
do not supply a counterexample to Proposition 5.1.  They do require a direct
roundoff analysis of this chosen implementation before a source-level guard
constant is claimed.

### Rigorous transforms and exact multiplication are not new

Steinke--Sainudiin rigorously extend Schönhage--Strassen-style FFT
multiplication using complex intervals, and Gong et al. implement an
interval-arithmetic FFT multiplier.  The TCHES 2025 Nussbaumer artifact is an
optimized, reproducible exact-polynomial-multiplication implementation.
Therefore neither “first rigorous FFT multiplier” nor “first optimized
Nussbaumer artifact” is defensible.

## Closest-art distinction

The closest theoretical source is HvH itself.  It has the exact operator and
the inverse bound, but its proved finite algorithm uses a truncated Neumann
series.  Its LU discussion is deliberately non-rigorous and does not give a
residual certificate, circular-band tail theorem, Woodbury realization, or
finite verification artifact.

The closest rigorous-numerics source is the Hölbig--Krämer--Diverio banded
solver.  It verifies enclosures for banded systems, but it does not address the
HvH Gaussian operator, certify an omitted infinite periodic tail, or combine
the HvH analytic inverse bound with a circular wraparound correction.

The closest classical stability theorem is Higham's Theorem 9.9 (attributed to
Wilkinson, with the row-dominant case also traced to Wendroff): complex
row-SDD matrices admit no-pivot LU with growth at most two.  Varah's bound then
turns the explicit dominance margin into an inverse bound.  These theorems make
the exact \(B\)- and \(H\)-factorization argument short; they do not identify the
HvH boundary-row split or prove \(\lVert V^TB^{-1}U\rVert_\infty<1\).

The closest Woodbury stability sources are Yip (1986), Ma et al. (2025), and
Hashemi--Nakatsukasa (2025/2026).  They analyze capacitance/core conditioning or
roundoff for generic low-rank updates and show why casual stability wording is
unsafe.  They do not exploit the HvH bound \(q<1/2\), prove strict row
dominance of this \(H\), include the omitted infinite Gaussian tail, or provide
the candidate's directed full-operator certificate.

The closest transform sources are Dutt--Rokhlin, Potts--Tasche and FINUFFT.
They bound NUFFT approximation error and provide fast software, but they do not
certify this inverse through directed interval residuals or target the HvH
normalized resampling stage.

The 2025 Wilber--Epperly--Barnett direct inverse NUDFT solver is important
counterevidence to any broad “first fast inverse nonuniform Fourier transform”
claim.  It uses hierarchical low-rank structure and supports large/multiple-
right-hand-side numerical problems, but it is not an interval-certified solve
of the HvH Gaussian matrix.

## Claim language

### Defensible now, if the referenced proof and tests remain accurate

> We give a finite-parameter, a posteriori certified implementation of the
> normalized one-dimensional Gaussian-resampling inverse used by
> Harvey--van der Hoeven.  A midpoint circular-banded LU/Woodbury solve is
> treated as untrusted; acceptance uses directed-ball residual evaluation, a
> proved omitted-Gaussian-tail bound for the full periodic operator, and the
> published inverse-norm bound.

> For the collision-free boundary-row split \(N_w=B+UV^T\), both \(B\) and
> \(H=I+V^TB^{-1}U\) are strictly row diagonally dominant.  In particular,
> exact no-pivot LU exists, and
> \(\kappa_\infty(B)\leq(1+q)/(1-q)\) and
> \(\kappa_\infty(H)\leq1/(1-2q)\).  Standard Gaussian-elimination analysis
> consequently gives an existential
> \(P=p+O(\log s+\log p)\) working-precision bound in the textbook
> floating-point model.

> This resolves the exact-breakdown and model-level conditioning/stability
> subproblem of the LU route suggested in HvH \S4.4.2 for this particular
> banded/Woodbury realization.  It does not supply an explicit guard constant
> for the repository's source arithmetic or complete the end-to-end
> multiplication error analysis.

> The method is a certified optional fast path: failure to certify triggers
> greater precision or bandwidth, or the published Neumann fallback.

> We did not locate this HvH-specific combination in the primary literature and
> public implementations listed in our dated search record.

If the checker continues to use the same Arb/python-flint backend, use:

> A separately coded checker re-evaluates the certificate through an independent
> formulation while sharing the Arb arithmetic backend.

Do **not** shorten this to “independently verified implementation.”

### Potentially defensible only after the release blockers below

> To our knowledge, this is the first public reproducible finite-parameter
> residual certificate for a banded/Woodbury realization of the HvH normalized
> Gaussian-resampling inverse.

This sentence requires a citable release, frozen dependency hashes, a final
prepublication database/expert search, and an explicit “to our knowledge”
qualifier.  The current Python path now meets the sparse-layout prerequisite.
Even then the sentence is a priority assertion, not a mathematical theorem.

### Indefensible

- “the first implementation of Harvey--van der Hoeven multiplication”;
- “the first implementation of HvH Gaussian resampling”;
- “the first rigorous/verified NUFFT”;
- “the first verified banded solver”;
- “the first Woodbury interval solver”;
- “the first rigorous interval FFT or exact multiplier”;
- “a proof that direct finite-precision LU of the full dense \(N\) always
  works”;
- “a complete solution of Harvey's LU-stability open problem,” without the
  boundary-Woodbury, textbook-model and source-level qualifications above;
- “a practical \(O(n\log n)\) integer multiplier” before a complete multiplier
  and audited end-to-end complexity proof exist;
- “independent verification” when generator and checker share the same
  implementation and arithmetic backend; or
- any unqualified “world first,” “optimal,” or “best asymptotic complexity”
  claim based solely on this audit.

## GO/NO-GO decision

### GO: narrow artifact and research note

Proceed under a title that names *certified Gaussian resampling*.  The central
mathematical claims may now include uniform strict diagonal dominance and exact
no-pivot existence for \(B,H\), plus the explicitly scoped model-level guard
corollary.  Keep the implementation claim a finite-instance residual-certified
fast path: arbitrary midpoint solver errors are harmless when the full-operator
certificate passes.  Preserve failures and retain the Neumann fallback.

### NO-GO: stronger theorem or multiplier claim at present

Do not upgrade the model-level \(P=p+O(\log s+\log p)\) statement to an explicit
source-level guard coefficient, direct-LU theorem for the full \(N\), or
implemented end-to-end \(O(n\log n)\) multiplier unless those results are
independently proved and the software matches the model.

### Release conditions and blockers to stronger claims

1. **Satisfied for the narrow release by scoping:** the implementation-level
   guard coefficient is still open, so every public statement calls the
   \(P=p+O(\log s+\log p)\) result model-level and makes the replayed residual
   the acceptance authority.  The missing coefficient blocks a stronger
   source-level stability theorem, not publication of finite certificates.
2. **Satisfied:** the theorem package states the finite hypotheses, circular
   convention, sharp tail, directed residual rules, the condition \(2w<s\),
   positivity, the specific boundary-row factorization, and whole-level
   fallback semantics.
3. **Satisfied by disclosure, not arithmetic independence:** the trusted base
   is documented and the dense checker is consistently described as an
   independent formulation sharing Arb.  An MPFI/C-XSC/MPFR-directed or exact
   rational checker would strengthen the artifact but is not claimed here.
4. **Open and scope-limiting:** interval uncertainty has not been propagated
   through the complete resampling maps or the multiplication error budget.
   This blocks a complete resampling or multiplier claim, not the local
   normalized-inverse component.
5. **Satisfied on the declared finite grid:** the 90/90 record, adversarial
   candidates, tiny/invalid domains, \(2w\ge s\), fallback limits, even-\(s\)
   rounding, and multiple Woodbury widths are preserved.  More extreme
   parameters remain valuable future hardening, not evidence of a theorem.
6. **Partly satisfied:** dependency versions, compiler versions, hardware
   context, commands, and the tested commit are frozen in the release record.
   A DOI archive remains future work and must precede any claim of permanent
   scholarly archiving.
7. **Still blocks a priority sentence:** before saying “first public,” repeat
   the search in MathSciNet, zbMATH and Google Scholar/Crossref, inspect forward
   citations of HvH and the closest verified-solver papers, and contact Harvey,
   van der Hoeven and Matthew Di Meglio about unpublished implementations.  The
   present release instead says only that no match was located in the inspected
   sources; this web audit cannot exclude private, unpublished, or differently
   named work.

## Recommended public identity

- **Repository:** `certified-hvdh-resampling`
- **Package/module:** `hvdh-cert`
- **Paper:** *Residual-Certified Gaussian Resampling for Harvey--van der Hoeven
  Multiplication: A Banded--Woodbury Finite-Parameter Artifact*
- **Short paper title:** *Residual-Certified Gaussian Resampling for
  Harvey--van der Hoeven Multiplication*
- **Theorem-forward alternative:** *Uniformly Conditioned Banded--Woodbury
  Gaussian Resampling for Harvey--van der Hoeven Multiplication*

Avoid repository names containing “full,” “practical nlogn multiplier,” or
“first,” because the artifact is a certified component rather than the complete
integer-multiplication algorithm.

## Search protocol and exact query record

Searches were run through general web search, targeted domain search, publisher
pages, arXiv, GitHub, author pages and artifact pages.  Primary papers, official
repositories and author-hosted documents were preferred.  The detailed source
and theorem/section matrix is in `LITERATURE_MATRIX.md`.

### HvH paper, implementations and project status

```text
Harvey van der Hoeven integer multiplication implementation Gaussian resampling code
site:github.com Harvey van der Hoeven integer multiplication n log n implementation
Harvey van der Hoeven CTAC 2020 implementation Gaussian resampling LU
"Integer multiplication in time O(n log n)" implementation
github "Gaussian resampling" "integer multiplication"
github "alpha^4" "t-s" "integer multiplication"
github "Harvey--van der Hoeven" multiplication implementation
"Gaussian resampling has not yet been implemented"
Matthew Di Meglio Gaussian resampling FFT Harvey
"Gaussian resampling" FFT implementation Harvey Di Meglio
"Gaussian resampling" "LU factorisation" FFT
"Gaussian resampling" prime length FFT code
```

### Rigorous and verified NUFFT/Gaussian resampling

```text
rigorous error bounds Gaussian gridding NUFFT interval arithmetic verified implementation
certified nonuniform FFT interval arithmetic rigorous error bound implementation
site:arxiv.org NUFFT rigorous error estimate Gaussian kernel
Potts Tasche error estimates nonequispaced fast Fourier transform Gaussian
2025 2026 verified NUFFT interval arithmetic rigorous implementation
2025 certified nonuniform fast Fourier transform rigorous error implementation
2026 interval arithmetic nonuniform Fourier transform solver
site:arxiv.org/abs/26 "NUFFT" "interval"
arxiv 24M1656694 Wilber Epperly Barnett superfast direct inversion nonuniform DFT
"Superfast Direct Inversion" arxiv Wilber Epperly Barnett code
github "Superfast Direct Inversion of the Nonuniform Discrete Fourier Transform"
```

### Structured and verified linear systems

```text
cyclic banded matrix Sherman Morrison Woodbury solver rigorous error residual verification
banded matrix periodic boundary Woodbury algorithm cyclic banded linear systems
verified banded linear systems interval arithmetic residual Krawczyk solver
residual certified approximate inverse linear system interval arithmetic theorem Rump verifylss
"Woodbury" "verified" linear system interval arithmetic
"banded" "verified solution" interval linear systems
"cyclic banded" interval arithmetic verified solver
"Sherman-Morrison-Woodbury" "interval" linear systems
Rump Verification methods rigorous results using floating-point arithmetic Acta Numerica 2010 publisher
Rump verified solution linear system residual norm bound approximate solution theorem
INTLAB verifylss official Rump documentation
Demko Moss Smith decay rates for inverses of band matrices 1984 Math Comp
inverse of banded matrices exponential decay theorem Demko primary source
cyclic banded Woodbury correction rank 2w solver paper
periodic banded matrix Woodbury solver rank correction
"An Accurate and Efficient Selfverifying Solver for Systems with Banded Coefficient Matrix"
Holbig Kramer Diverio selfverifying solver banded coefficient matrix publication
BLSS verified solver banded matrices C-XSC Holbig Kramer
```

### Follow-up: diagonal dominance, no-pivot LU and Woodbury stability

```text
Higham Higham complex strictly diagonally dominant matrices Gaussian elimination no pivoting growth factor backward error primary paper
George Ikramov diagonally dominant matrices Gaussian elimination growth factor no pivoting
\"diagonally dominant\" \"no pivoting\" backward error Higham
complex row diagonally dominant matrix Gaussian elimination without pivoting growth factor theorem
site:eprints.maths.manchester.ac.uk Higham diagonally dominant Gaussian elimination no pivoting backward error
site:epubs.siam.org Higham row diagonally dominant matrices Gaussian elimination without pivoting
Nicholas Higham diagonally dominant matrices no pivoting growth factor 2 original theorem reference
\"row diagonally dominant\" \"growth factor\" Gaussian elimination 2 primary
Wilkinson 1961 diagonally dominant matrices Gaussian elimination growth factor 2 original paper
J H Wilkinson row diagonally dominant Gaussian elimination no pivoting 2 theorem
\"growth factor\" \"diagonally dominant by rows\" Wilkinson
general diagonally dominant matrix Gaussian elimination componentwise backward error no pivoting Higham theorem
\"componentwise backward error\" \"row diagonally dominant\" Gaussian elimination
\"diagonally dominant and banded matrices\" Higham Gaussian elimination error bounds
banded row diagonally dominant Gaussian elimination without pivoting backward stable theorem
Varah 1975 lower bound smallest singular value strictly diagonally dominant matrix infinity norm inverse theorem
complex strictly diagonally dominant matrix inverse infinity norm bound Varah 1975
Woodbury core conditioning I + V A inverse U norm bound diagonally dominant
Sherman Morrison Woodbury stability condition core matrix I+V A inverse U backward error
Yip 1986 stability rank-p modification linear system Sherman Morrison Woodbury formula
\"A note on the stability of solving a rank-p modification\"
\"Harvey\" \"van der Hoeven\" \"diagonal dominance\" Gaussian resampling
\"Gaussian resampling\" \"diagonally dominant\" LU
\"circular banded\" Harvey van der Hoeven LU error analysis
\"N = I + E\" \"Woodbury\" Gaussian resampling
site:epubs.siam.org \"Bounding the Error in Gaussian Elimination for Tridiagonal Systems\" Higham DOI
site:dl.acm.org Wilkinson \"Error Analysis of Direct Methods of Matrix Inversion\" 1961
site:ams.org \"Gaussian elimination is stable for the inverse of a diagonally dominant matrix\"
site:arxiv.org 2510.01696 Sherman Morrison instability iterative refinement
\"A Note on the Stability of Solving a Rank-p Modification\" Yip 1986 DOI
site:sciencedirect.com Varah 1975 lower bound smallest singular value matrix DOI
site:epubs.siam.org \"Large Growth Factors in Gaussian Elimination with Pivoting\"
site:linkaima.github.io SMW stability Theorem 2 Theorem 6
```

### Exact multiplication and adjacent Nussbaumer artifacts

```text
"Interval Arithmetic-based FFT for Large Integer" multiplication 2022
certified FFT integer multiplication interval arithmetic implementation
rigorous FFT multiplication interval arithmetic exact integer multiplication software
Arb exact integer multiplication FFT certified rounding
Nussbaumer polynomial multiplication implementation artifact TCHES 2025 Hwang Kim Seo
site:artifacts.iacr.org/tches/2025 Nussbaumer multiplication
Nussbaumer convolution GPU implementation exact polynomial multiplication
Nussbaumer polynomial multiplication optimized implementation artifact
```

## Audit limitations

This was a broad adversarial web and primary-source audit current to the stated
date, not a formal exhaustive review of every language, patent, thesis, private
repository, conference presentation, or unpublished manuscript.  Search engines
do not reliably index code or terminology such as “resampling,” “spreading,”
“gridding,” “periodic band,” and “bordered band” consistently.  Database access
and direct expert confirmation remain necessary before any public priority
claim.  The correct logical conclusion is “no matching source was located in
this recorded search,” never “therefore no such work exists.”
