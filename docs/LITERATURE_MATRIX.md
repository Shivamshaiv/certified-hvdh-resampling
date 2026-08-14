# Literature matrix: certified HvH Gaussian resampling

**Cutoff:** 2026-08-14
**Purpose:** identify the closest primary art for a residual-certified
circular-banded/Woodbury inverse for the Harvey--van der Hoeven Gaussian
resampling stage.  This matrix records overlap and counterevidence; it does not
turn an unsuccessful search into a proof of novelty.

## Feature key

| Code | Feature |
|---|---|
| H | Targets the normalized HvH Gaussian-resampling operator |
| B | Exploits banded/local structure |
| W | Uses a low-rank periodic/cyclic correction or Woodbury identity |
| R | Uses rigorous interval/residual verification of a computed solve |
| T | Accounts rigorously for truncation relative to the full operator |
| A | Supplies a finite runnable artifact |

The candidate aims for **H+B+W+R+T+A**.  A mark means that a source has the
feature in a relevant sense, not that its theorem or implementation is
interchangeable with the candidate.

## Closest-art feature comparison

| Source | H | B | W | R | T | A | Consequence for novelty |
|---|:---:|:---:|:---:|:---:|:---:|:---:|---|
| Harvey--van der Hoeven (2021), proved method | ✓ |  |  | analytic bounds, not runtime intervals | ✓ |  | Exact target and certified Neumann route are prior art. |
| Harvey--van der Hoeven \S4.4.2 / Harvey CTAC slides, proposed LU route | ✓ | ✓ |  |  | informal truncation discussion |  | Banded LU acceleration is explicitly prior art.  The repository now resolves exact breakdown/conditioning for one Woodbury realization, not every source-level error obligation. |
| `mackeper/integer-multiplication` | ✓ | partial |  |  | fixed numerical truncation only | ✓ | Public HvH Gaussian-resampling code exists, but is dense ordinary floating point and uncertified. |
| Dutt--Rokhlin (1993) | related Gaussian resampling | ✓ |  | analytic approximation bound | ✓ | algorithm | Gaussian spreading/deconvolution and error analysis are prior art. |
| Potts--Tasche (2021) | related NFFT | ✓ |  | rigorous analytic error bounds | ✓ |  | Uniform window-error theorems are prior art, but not a verified inverse solve. |
| FINUFFT (2019--present) | related NUFFT | ✓ |  | rigorous kernel-error estimates, ordinary floating runtime | ✓ | ✓ | Fast high-accuracy Gaussian-adjacent NUFFT software is prior art. |
| Wilber--Epperly--Barnett (2025) | inverse NUDFT, not HvH | hierarchical low rank | ✓ in a broad structural sense | numerical validation, not interval certification |  | code described/released with paper | Broad “first fast inverse NUDFT” wording is false. |
| Rump (2010) / INTLAB |  | possibly sparse | approximate-inverse corrections | ✓ |  | ✓ | Residual/inclusion certification is standard rigorous numerics. |
| Hölbig--Krämer--Diverio (2003/2004) |  | ✓ |  | ✓ |  | ✓ | “First verified banded LU solver” is false. |
| Cyclic/periodic banded solver literature |  | ✓ | ✓ | ordinarily no |  | some code/pseudocode | Banded plus low-rank wraparound is not new. |
| Steinke--Sainudiin (2010); Gong et al. (2022) | exact multiplication, not HvH |  |  | ✓ for FFT rounding | ✓ | ✓ | Rigorous interval-transform multiplication is prior art. |
| Hwang--Kim--Seo (2025) Nussbaumer artifact | exact polynomial multiplication | recursive convolution |  | exact arithmetic/testing, not interval solve | n/a | ✓ | Optimized Nussbaumer artifacts are prior art. |
| Repository candidate at this audit | ✓ | ✓; exactly \(s(2w+1)\) retained entries | ✓ | ✓ via Arb balls | ✓ via explicit full-operator tail | ✓; reported 90/90 validation | The H+B+W+R+T+A composition, plus HvH-specific uniform core conditioning, was not located; priority remains unproved. |

### Conditioning and stability comparison

| Source | Exact no-pivot existence | Quantitative conditioning/growth | Finite-precision result | Relevance to the candidate |
|---|---|---|---|---|
| Wilkinson (1961), Wendroff (1966), Higham Theorem 9.9 | Yes for nonsingular row/column-DD matrices over \(\mathbb C\) | Growth factor at most two | Standard GE bounds; Higham Theorems 9.3--9.4 and \S9.5 banded refinements | Supplies the generic theorem for both \(B\) and \(H\); not HvH-specific. |
| Varah (1975) | Nonsingularity follows from strict DD | Explicit \(\|A^{-1}\|_\infty\) from the row margin | Perturbation/conditioning bound, not an implementation | Supplies the \(B^{-1}\) and \(H^{-1}\) style inequalities. |
| George--Ikramov (2004) | Yes even when the factored matrix is the inverse of a row/column-DD matrix | Growth at most \(1+\sigma<2\) | Exact-growth theorem | Strong adjacent result, but \(H\) is not presented as the inverse of a DD matrix and this theorem is not needed for Proposition 5.1. |
| Yip (1986) | Conditional on invertibility | Bounds conditioning of the SMW capacitance matrix for suitable factors | Conditional SMW stability result | Establishes that core conditioning is classical and factorization-dependent. |
| Ma--Boutsikas--Ghadiri--Drineas (2025) | Assumed | Norm bounds involving approximate base/core inverses | Theorems 2 and 6 give forward/backward error bounds | Closest current generic SMW-inverse analysis; no HvH/tail/interval certificate. |
| Hashemi--Nakatsukasa (2025/2026) | Assumed | Shows core conditioning alone does not settle stability | Direct SM can be unstable; iterative refinement analyzed | Requires care in any source-level Woodbury claim. |
| Repository Proposition 5.1 | Yes for the specific \(B,H\) when \(2w<s\), positive weights and \(q<1/2\) | \(\kappa_\infty(B)\le(1+q)/(1-q)\), \(\kappa_\infty(H)\le1/(1-2q)\) | Model-level \(P=p+O(\log s+\log p)\); explicit source coefficient open | Plausible HvH-specific specialization; no matching inspected source. |

## Primary-source matrix

### 1. Harvey--van der Hoeven and direct implementation evidence

| Primary source | Exact location inspected | What it establishes | Distinction / counterevidence |
|---|---|---|---|
| David Harvey and Joris van der Hoeven, [*Integer multiplication in time \(O(n\log n)\)*](https://doi.org/10.4007/annals.2021.193.2.4), *Annals of Mathematics* 193 (2021); [author PDF](https://www.texmacs.org/joris/nlogn/nlogn.pdf) | Theorems 4.1 and 4.2; Lemma 4.6; Proposition 4.7; \S\S4.4.2--4.4.3 | Defines the multidimensional Gaussian resampling problem and identity; normalizes the matrix as identity plus a small error; proves the inverse-norm control; gives a finite Neumann-series algorithm.  \S4.4.2 explicitly proposes LU as a faster alternative and sketches cost expectations while declining the intricate error analysis.  \S4.4.3 connects the construction to Dutt--Rokhlin. | This is the exact mathematical baseline.  The candidate may add a full-operator residual certificate and finite artifact, but cannot claim the operator, inverse bound, rigorous resampling, or LU idea. |
| David Harvey, [*Integer multiplication in time \(O(n\log n)\)*, CTAC 2020 slides](https://web.maths.unsw.edu.au/~davidharvey/talks/ctac2020.pdf) | Printed slides 17, 36--37, 40--44 | Slide 17 reports only small/toy Gaussian-resampling implementations and work with Matthew Di Meglio.  Slides 36--37 predict favorable banded-LU numerical behavior and a per-right-hand-side cost on the order of \(tp^{1/2}\), and report that a proof was not found.  Slides 40--43 present the Neumann fallback.  Slide 44 poses rigorous LU behavior as an open problem. | Strongest counterevidence to “we invented the fast path.”  Proposition 5.1 plus standard DD error theory now resolves exact pivot breakdown and model-level guard precision for the repository's boundary-row Woodbury realization, but not a source-level fixed-point/ball error theorem for every operation proposed on slides 36--37. |
| Harvey, [official \(O(n\log n)\) multiplication FAQ](https://web.maths.unsw.edu.au/~davidharvey/research/nlogn/index.html) | FAQ items 2 and 3 | States that the paper is not pseudocode, that implementation plans were not then concrete, and that crossover/parameter optimization is unknown. | Supports motivation, not priority.  It must not be cited as proving that no later or private implementation exists. |
| [`mackeper/integer-multiplication`](https://github.com/mackeper/integer-multiplication/tree/09f2abd36ac4a0e2cbd066d238db7c16b53a5832), audited immutable commit `09f2abd36ac4a0e2cbd066d238db7c16b53a5832` | [`README.md`](https://github.com/mackeper/integer-multiplication/blob/09f2abd36ac4a0e2cbd066d238db7c16b53a5832/README.md); [`src/gaussian_resampling.cpp`](https://github.com/mackeper/integer-multiplication/blob/09f2abd36ac4a0e2cbd066d238db7c16b53a5832/src/gaussian_resampling.cpp) | A public attempt to implement the HvH algorithm, including Gaussian-resampling source.  The inspected file uses ordinary complex floating types, a fixed truncation value (`m = 10`), and dense matrix allocation. | Defeats “first public HvH/Gaussian-resampling code.”  It does not defeat the narrow residual-certificate claim. |

### 2. Gaussian resampling and rigorous NUFFT error analysis

| Primary source | Exact location inspected | What it establishes | Distinction / counterevidence |
|---|---|---|---|
| Alok Dutt and Vladimir Rokhlin, [*Fast Fourier Transforms for Nonequispaced Data*](https://doi.org/10.1137/0914081), *SIAM Journal on Scientific Computing* 14 (1993) | Algorithms 1 and 2; Gaussian spreading/deconvolution error analysis; also identified by HvH \S4.4.3 | Foundational Gaussian-gridding NUFFT algorithms with analytic control of approximation error. | The Gaussian localization idea and fast gridding are not new.  The paper does not verify an HvH inverse by outward interval residuals. |
| Daniel Potts and Manfred Tasche, [*Uniform error estimates for nonequispaced fast Fourier transforms*](https://doi.org/10.1007/s43670-021-00017-z) | Lemmas 2 and 4; Theorem 2; \S5 window specializations | Gives uniform NFFT approximation-error bounds from window properties and specializes them to concrete windows. | Close analytic tail/error art.  It does not contain the normalized HvH linear system, a banded/Woodbury inverse, or runtime interval inclusion. |
| Alex H. Barnett, Jeremy Magland and Ludvig af Klinteberg, [*A Parallel Nonuniform Fast Fourier Transform Library Based on an “Exponential of Semicircle” Kernel*](https://doi.org/10.1137/18M120885X), *SIAM J. Sci. Comput.* 41 (2019); [FINUFFT repository](https://github.com/flatironinstitute/finufft) | Paper \S\S2--4, especially kernel/error analysis and implementation; repository documentation and tests | Develops rigorous asymptotic kernel-width/error estimates and a highly optimized NUFFT library. | Defeats broad novelty claims about fast high-accuracy NUFFT software or rigorous kernel-error bounds.  Runtime arithmetic is not an interval proof of an inverse solve. |
| Jens Keiner, Stefan Kunis and Daniel Potts, [NFFT3 documentation and publications](https://www-user.tu-chemnitz.de/~potts/nfft/doc.php), including *Using NFFT 3---a software library for various nonequispaced fast Fourier transforms*, ACM TOMS 36 (2009), Article 19 | Library documentation; ACM TOMS algorithm/library description | Mature public implementation of many NFFT variants. | Further counterevidence to “first implemented Gaussian/nonuniform resampling.”  It does not target the HvH inverse certificate. |
| Heather A. Wilber, Ethan N. Epperly and Alex H. Barnett, [*Superfast Direct Inversion of the Nonuniform Discrete Fourier Transform*](https://doi.org/10.1137/24M1656694), *SIAM J. Sci. Comput.* 47(3) (2025); [arXiv:2404.13223](https://arxiv.org/abs/2404.13223) | Abstract; hierarchical structured least-squares algorithm; complexity discussion; numerical experiments | A direct inverse NUDFT solver using hierarchically semiseparable structure, multiple right-hand sides, and large numerical experiments. | Very close in purpose but different in operator and certification.  Defeats “first superfast/direct inverse NUDFT.” |
| [Type-III direct NUDFT solver, arXiv:2512.03733](https://arxiv.org/abs/2512.03733) | Abstract; algorithm and numerical-experiment sections | Extends structured direct inversion to a Type-III nonuniform transform setting. | Current-to-2026 adjacent art; no inspected interval/HvH full-operator certificate. |
| [Two-dimensional Type-II direct NUDFT solver, arXiv:2607.00928](https://arxiv.org/abs/2607.00928) | Abstract; algorithm and numerical-experiment sections | Extends direct structured NUDFT solution to a 2D setting. | Current-to-cutoff adjacent art.  It narrows any broad inverse-transform claim but does not match H+B+W+R+T+A. |

**Search result, not an absence theorem:** no inspected NUFFT source combined
directed interval execution, the HvH normalized inverse, a circular-banded
candidate solve, and a full-operator residual certificate.  “Verified NUFFT” is
terminologically unstable: some authors mean an analytic error theorem, others
validated numerics, and others only regression against a direct transform.

### 3. No-pivot LU, diagonal dominance, and Woodbury stability

| Primary source | Exact location inspected | What it establishes | Distinction / counterevidence |
|---|---|---|---|
| J. H. Wilkinson, [*Error Analysis of Direct Methods of Matrix Inversion*](https://doi.org/10.1145/321075.321076), *J. ACM* 8 (1961), 281--330 | pp. 288--289 (column-diagonally-dominant case), as cross-indexed by Higham, Theorem 9.9 | Gaussian elimination without pivoting exists for a nonsingular complex diagonally dominant matrix and has growth factor below two. | Exact nonbreakdown and bounded growth for a DD factorization are classical, not candidate novelty. |
| Burton Wendroff, *Theoretical Numerical Analysis* (Academic Press, 1966) | pp. 122--123 (row-diagonally-dominant case), as cross-indexed by Higham, Theorem 9.9 | Supplies the row-DD analogue of Wilkinson's result. | The candidate cannot claim a new generic row-DD LU theorem. |
| Nicholas J. Higham, [*Accuracy and Stability of Numerical Algorithms*, 2nd ed.](https://doi.org/10.1137/1.9780898718027) (SIAM, 2002) | Theorems 9.3, 9.4, and 9.9; equation (9.17); \S\S9.3, 9.5, and 9.7 | Gives factorization and triangular-solve backward-error bounds, the complex row/column-DD no-pivot growth theorem, \(\lVert |L||U|\rVert_\infty\le(2n-1)\lVert A\rVert_\infty\) in the row-DD case, and banded refinements replacing dimension-dependent \(\gamma_n\) terms by bandwidth-dependent terms. | This is the principal generic route from Proposition 5.1 to the model-level guard statement \(P=p+O(\log s+\log p)\).  It does not analyze the HvH entries, the Woodbury assembly, Arb balls, or a concrete source-level guard coefficient. |
| Nicholas J. Higham and Desmond J. Higham, [*Large Growth Factors in Gaussian Elimination with Pivoting*](https://doi.org/10.1137/0610012), *SIAM J. Matrix Anal. Appl.* 10 (1989), 155--164; [author PDF](https://webhomes.maths.ed.ac.uk/~dhigham/Publications/P3.pdf) | equation (1.1), Theorem 2.1, and \S3 | Constructs large-growth examples and distinguishes growth-factor bounds from right-hand-side-specific backward behavior. | Not a DD counterexample, but it prevents replacing an actual roundoff proof with an informal appeal to good conditioning. |
| J. M. Varah, [*A lower bound for the smallest singular value of a matrix*](https://doi.org/10.1016/0024-3795(75)90112-3), *Linear Algebra Appl.* 11 (1975), 3--5 | Main theorem, pp. 3--5 | For a complex strictly row-DD matrix, \(\lVert A^{-1}\rVert_\infty\le[\min_i(|a_{ii}|-\sum_{j\ne i}|a_{ij}|)]^{-1}\). | The inverse-norm step used for \(B\) and \(H\) is classical; the HvH-specific margins are the possible new part. |
| Alan George and Khakim D. Ikramov, [*Gaussian elimination is stable for the inverse of a diagonally dominant matrix*](https://doi.org/10.1090/S0025-5718-03-01591-6), *Math. Comp.* 73 (2004), 653--657; [AMS PDF](https://www.ams.org/mcom/2004-73-246/S0025-5718-03-01591-6/S0025-5718-03-01591-6.pdf) | \S2 preliminaries; \S3 proof of the main theorem stated in the abstract | If \(B\) is complex row DD with dominance ratio \(\sigma<1\), GE without pivoting on \(A=B^{-1}\) exists and its growth is at most \(1+\sigma\); likewise for column DD. | Strong adjacent art, but Proposition 5.1 factors matrices shown directly DD.  It neither identifies the HvH boundary core nor proves the candidate's residual certificate. |
| Nicholas J. Higham, [*Bounding the Error in Gaussian Elimination for Tridiagonal Systems*](https://doi.org/10.1137/0611036), *SIAM J. Matrix Anal. Appl.* 11 (1990), 521--530 | Theorem 4.1 and the diagonally-dominant tridiagonal discussion | Gives a sharper \(|L||U|\le3|A|\) bound and computable error bounds for the tridiagonal DD case. | Confirms that bandwidth-specific DD estimates are established art, but the theorem is too narrow to cover a general half-bandwidth \(w\) or the rank-\(2w\) core. |
| E. L. Yip, [*A Note on the Stability of Solving a Rank-\(p\) Modification of a Linear System by the Sherman--Morrison--Woodbury Formula*](https://doi.org/10.1137/0907034), *SIAM J. Sci. Stat. Comput.* 7 (1986), 507--513 | Main conditioning/stability theorem and the discussion surrounding the SMW capacitance matrix | Gives conditional stability and conditioning results for an SMW solve, with dependence on the chosen low-rank factors. | Generic Woodbury-core conditioning is prior art.  It does not imply that every factorization of the HvH correction is stable. |
| Linkai Ma, Christos Boutsikas, Mehrdad Ghadiri, and Petros Drineas, [*A Note on the Stability of the Sherman--Morrison--Woodbury Formula*](https://linkaima.github.io/files/SMW_paper.pdf), arXiv:2504.04554 (2025) | Theorems 2 and 6; Corollary 7 | Bounds forward and backward error when base and core inverses are approximate; specializes to a small-update regime. | Closest current generic finite-precision SMW analysis found.  It has no HvH Gaussian tail, interval residual, or boundary-row DD observation. |
| Behnam Hashemi and Yuji Nakatsukasa, [*Instability of the Sherman--Morrison formula and stabilization by iterative refinement*](https://arxiv.org/abs/2510.01696), arXiv:2510.01696 (2025; revised 2026) | Algorithm 1; \S3 instability analysis; Algorithm 2 and iterative-refinement results | Shows that direct Sherman--Morrison can be backward unstable in relevant regimes and analyzes a refinement remedy. | Current counterevidence to the claim that a well-conditioned-looking core automatically makes a Woodbury implementation backward stable.  The candidate still needs its explicit source-level operation analysis or an accepted residual certificate. |

**Conclusion from this block.**  Strict diagonal dominance, no-pivot LU,
inverse-norm bounds, banded GE error bounds, and conditional SMW stability are
all prior art.  No inspected source identifies the particular HvH boundary-row
split and proves that *both* its band matrix \(B\) and core
\(H=I+V^TB^{-1}U\) have dimension-independent DD margins.  That specialization,
not the generic linear algebra, is the defensible candidate contribution.

### 4. Verified linear algebra

| Primary source | Exact location inspected | What it establishes | Distinction / counterevidence |
|---|---|---|---|
| Siegfried M. Rump, [*Verification methods: rigorous results using floating-point arithmetic*](https://doi.org/10.1017/S096249291000005X), *Acta Numerica* 19 (2010), 287--449; [institutional record](https://tore.tuhh.de/entities/publication/dee47218-ca2f-4cfa-9ada-0c60b14a9097) | Algorithm 10.7 and Theorem 10.8; surrounding linear-system verification section | General approximate-inverse/residual interval machinery for proving existence, uniqueness and enclosures, including multiple right-hand sides. | The residual-certificate principle is established prior art.  The candidate's plausible contribution is its HvH-specific analytic bridge from a finite band residual to the full operator. |
| Siegfried M. Rump, [INTLAB](https://www.tuhh.de/ti3/rump/intlab/) | `verifylss`/verified linear-system facilities; interval FFT and residual facilities in official documentation | A mature executable environment for verified linear solves and interval transforms. | Defeats claims that executable verified solves or interval FFTs are new. |
| Siegfried M. Rump, [*Verified Bounds for Least Squares Problems and Underdetermined Linear Systems*](https://doi.org/10.1137/110840248), *SIAM J. Matrix Anal. Appl.* | Main verified least-squares algorithms and sparse-system discussion | Extends verified numerical linear algebra beyond square dense systems. | Shows that approximate numerical structure plus verified correction is a general established strategy. |
| Carlos A. Hölbig, Walter Krämer and Tiarajú A. Diverio, [*An Accurate and Efficient Selfverifying Solver for Systems with Banded Coefficient Matrix*](https://doi.org/10.1016/S0927-5452(04)80038-8), ParCo 2003 proceedings, pp. 283--290; [author PDF](https://www2.math.uni-wuppertal.de/org/WRST/xsc-frame/projekte/brasilien/parco-holbig.pdf) | Algorithm/implementation sections describing approximate banded LU and C-XSC enclosure; numerical results | A purpose-built self-verifying banded solver for point and interval data. | Closest rigorous-numerics counterexample.  “First interval-certified banded LU” is untenable.  It does not handle the HvH omitted infinite Gaussian tail or periodic Woodbury corners. |

### 5. Banded, periodic and low-rank structure

| Primary source | Exact location inspected | What it establishes | Distinction / counterevidence |
|---|---|---|---|
| Stephen Demko, William F. Moss and Philip W. Smith, [*Decay rates for inverses of band matrices*](https://doi.org/10.1090/S0025-5718-1984-0758197-9), *Math. Comp.* 43 (1984); [AMS PDF](https://www.ams.org/mcom/1984-43-168/S0025-5718-1984-0758197-9/S0025-5718-1984-0758197-9.pdf) | Main inverse-decay theorems | Proves exponential off-diagonal decay of inverses under appropriate hypotheses. | General theoretical precedent for localized inverses.  It does not provide the HvH residual/tail certificate and its hypotheses must not be silently imported. |
| [Periodic \(k\)-banded inverse algorithm, arXiv:1105.2515](https://arxiv.org/abs/1105.2515) | Abstract and constructive inverse algorithm | Treats periodic banded matrix inversion through structure. | Periodic/cyclic band structure is established art. |
| [Cyclic heptadiagonal solver using Sherman--Morrison--Woodbury, arXiv:1011.4580](https://arxiv.org/abs/1011.4580) | Main algorithm and low-rank correction formula | Converts a cyclic banded problem to an ordinary banded solve plus low-rank correction. | Direct counterevidence to generic novelty of the proposed corner treatment. |
| [Efficient cyclic-banded inverse algorithm, arXiv:2403.05048](https://arxiv.org/abs/2403.05048) | Abstract; algorithm and complexity sections | Recent structured cyclic-banded inversion work. | Current adjacent art; not interval verified and not HvH-specific. |

The Woodbury identity itself is classical, and searches also located interval
uses of Sherman--Morrison--Woodbury in unrelated applications.  The candidate
must not present “Woodbury plus intervals” as the central new theorem.

### 6. Rigorous exact multiplication and Nussbaumer artifacts

| Primary source | Exact location inspected | What it establishes | Distinction / counterevidence |
|---|---|---|---|
| Karl Steinke and Raazesh Sainudiin, [*A Rigorous Extension of the Schönhage--Strassen Integer Multiplication Algorithm Using Complex Interval Arithmetic*](https://arxiv.org/abs/1006.0405) (2010) | Abstract; interval-FFT construction; implementation and experimental sections | Uses complex interval arithmetic to certify FFT-based large-integer products and reports a finite implementation. | “First rigorous interval FFT multiplier” is false.  This is not HvH Gaussian resampling. |
| Zibo Gong et al., [*Interval Arithmetic-based FFT for Large Integer Multiplication*](https://users.ece.cmu.edu/~franzf/papers/hpec_2022_Zibo-abstract.pdf), IEEE HPEC 2022 | Primary author-hosted abstract and implementation summary | Implements interval-arithmetic FFT multiplication and reports performance/accuracy motivation. | Independent modern counterevidence to broad rigorous-multiplication priority claims. |
| Seonghyeon Hwang, Kyungbae Kim and Hwajeong Seo, *Multiplying Polynomials without Powerful Multiplication Instructions*, [TCHES 2025(1) artifact](https://artifacts.iacr.org/tches/2025/a1/), DOI [10.46586/tches.v2025.i1.160-202](https://doi.org/10.46586/tches.v2025.i1.160-202); [source repository](https://github.com/vincentvbh/PolyMul_Without_PowerfulMul) | Paper implementation/engineering sections; artifact `README`, examples, tests and benchmark scripts | Optimizes exact polynomial multiplication using Nussbaumer/Toom-style techniques and supplies a reproducible artifact. | Defeats “first optimized Nussbaumer implementation/artifact.”  It does not overlap the HvH inverse certificate. |
| [`zn_poly` Nussbaumer tuning source](https://sources.debian.org/src/libzn-poly/0.8-1/nussbaumer-tune.c/) | `nussbaumer-tune.c` | Older public auto-tuning machinery for Nussbaumer multiplication. | Additional evidence that parameter-tuned Nussbaumer code is longstanding. |

## The exact gap that remains plausible

After subtracting the prior art above, the narrow candidate gap is:

1. specialize to the exact normalized HvH one-dimensional resampling matrix and
   its published \((1-q)^{-1}\) inverse bound;
2. prove an explicit uniform row-tail \(\Delta_w\) between the full periodic
   Gaussian operator and its circular band;
3. use the boundary-row decomposition \(N_w=B+UV^T\), with a genuinely banded
   \(B\) and rank-\(2w\) periodic correction;
4. prove from \(\|B-I\|_\infty<q<1/2\) and
   \(\|V^T\|_\infty<q\) that both \(B\) and
   \(H=I+V^TB^{-1}U\) are strictly row diagonally dominant, so their exact
   no-pivot LU factorizations exist and their condition numbers have explicit
   dimension-independent bounds;
5. combine those margins with standard DD/banded GE error theory to obtain the
   model-level guard statement \(P=p+O(\log s+\log p)\), while leaving a
   concrete source-level fixed-point/ball guard coefficient as an explicit open
   obligation;
6. re-evaluate \(\|y-N_w\widehat x\|_\infty+
   \Delta_w\|\widehat x\|_\infty\) with directed enclosures; and
7. emit a finite, replayable certificate from a true sparse implementation and
   fall back safely on failure.

No inspected source contains all seven.  Items 1 and 3, the generic ingredients
behind 4--5, and the general verification principle in 6 are individually prior
art.  The plausible original work is the exact HvH assembly, the specialized
tail/certificate theorem, the observation that this particular boundary split
makes *both* \(B\) and \(H\) uniformly DD, and the reproducible sparse artifact.
This supports a limited resolution of the exact-breakdown and model-conditioning
part of HvH \S4.4.2 for this realization.  It is deliberately narrower than a
complete resolution of \S4.4.2 or a new integer-multiplication complexity theorem.

## Current artifact versus the claim

The local Python implementation inspected during this audit includes a
normalized banded-solve module and a separately coded validator.  Source and
test inspection show that the production candidate now stores exactly
\(s(2w+1)\) row entries, performs the residual scan over those sparse rows, and
uses band dictionaries plus a rank-\(2w\) boundary core.  Dense matrices occur
only in the deliberately independent validator/oracle path, not in the claimed
production layout.  The recorded validation grid reports 90/90 successful
cross-checks.

Two boundaries must remain visible.  Both candidate and validator rely on
`python-flint`/Arb, so the checker is independent in formulation and code path,
not in arithmetic backend.  And 90/90 is `COMPUTATIONALLY VERIFIED` evidence,
not proof of uniform termination or a source-level roundoff constant.  Exact
no-pivot existence and a model-level guard theorem are now proved, but the
explicit guard coefficient for the actual fixed-point/ball operation sequence
remains open.  Independently, the full-operator residual certificate makes every
*accepted* enclosure sound even if an attempted fast solve suffers unexpected
roundoff; failure must still trigger more precision or the proved fallback.

The release additionally includes a dependency-free C++ producer and a
separately coded 384-bit Arb consumer.  Its fixed 4-case replay checks 86
coefficients, exact certificate identities, basis agreement with the private
C++ table, infinite tails, and dense full-operator solution containment.  This
adds finite cross-language and arithmetic diversity; it does not convert the
artifact into a formal source-level proof.

## Sources that would change the verdict

The narrow GO should be re-opened immediately if any of the following is found:

- an HvH or Di Meglio implementation with rigorous banded-LU error control;
- a later HvH follow-up proving or implementing the \S4.4.2 fast path;
- an earlier source proving the same boundary-row split makes both \(B\) and its
  Woodbury core uniformly strictly diagonally dominant, or deriving the same
  guard theorem;
- a verified NUFFT inverse whose operator specializes directly to the HvH
  normalization and whose certificate includes the omitted periodic Gaussian
  tail;
- an interval cyclic-banded/Woodbury package with the same full-operator
  specialization and a citable finite artifact; or
- an unpublished repository or thesis disclosed by the original authors.

Conversely, the narrow GO becomes materially stronger after an independent
arithmetic checker, archived reproducible release, forward-citation audit, and
direct expert inquiry.  Until then, the precise recorded wording is: **no match
was located in the inspected sources**.
