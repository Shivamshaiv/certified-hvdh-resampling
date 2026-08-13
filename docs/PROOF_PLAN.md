# Proof Plan

## 1. The object being proved

There are three different statements that must not be conflated.

### Algorithm theorem

For two `n`-bit integers, the Harvey--van der Hoeven construction performs
`O(n log n)` bit operations in the deterministic multitape Turing-machine model.
This is the published theorem.

### Implementation refinement theorem

The C++ modules refine the mathematical maps used in that construction: exact
integer encodings, explicitly specified rounding, transform layouts, resampling
maps, and recursive calls.  This is the main new proof burden of the repository.

### Machine performance

Wall-clock performance on a RAM machine is an empirical question.  The theorem
profile is expected to be much slower than practical GMP-style algorithms at all
reachable sizes.  Performance engineering is deliberately secondary to the first
two statements.

## 2. Module-by-module refinement

Every module receives four artifacts:

1. a mathematical input/output specification;
2. an executable implementation;
3. a correctness argument, with tests as bug detectors rather than substitutes
   for proof; and
4. an explicit cost expression in the repository's cost vocabulary.

The intended dependency chain is:

```text
32-bit limbs
  -> signed fixed-point complex arithmetic (Section 2)
  -> Kronecker substitution in the synthetic ring (Lemma 2.5)
  -> synthetic multidimensional FFTs / Nussbaumer transforms (Section 3)
  -> Bluestein convolution (Theorem 3.1)
  -> Gaussian resampling and stable inverse (Section 4)
  -> Section 5 parameter selection and convolution
  -> exact integer reconstruction
  -> recursive integer multiplication
```

No upper layer may call an untracked multiplication primitive.

## 3. Proof profiles

### `paper-baseline`

This follows the detailed unconditional argument with `d=1729`, `p=6b`, and
`n0=2^(d^12)`.  It is the first theorem target.

### `toy`

Small dimensions and thresholds permit end-to-end execution and aggressive
randomized testing.  A toy profile checks code paths but does **not** inherit the
paper's asymptotic theorem unless its own recurrence is separately proved.

### `optimized`

This will instantiate the seven Section 5.4 modifications.  It remains disabled
until the sketch is expanded into explicit algorithms and constants.

## 4. Making every constant explicit

Each asymptotic lemma will be converted into a record containing:

- domain preconditions;
- exact error bound in integer ULP units;
- exact count and maximum size of recursive multiplication calls;
- linear/additive work bounds with named coefficients;
- storage bound;
- child-size bound; and
- the code revision that realizes the record.

The final recurrence will therefore be generated from module certificates, not
copied by hand into a proof document.  The first conservative target is a bound of
the form

```text
M(n) <= (12 T / r) M(3 r p) + A0 n log2(n) + A1 n + A2
```

with concrete integers `A0`, `A1`, and `A2`.  Dividing by `n log n` and substituting
the exact parameter inequalities must produce a strict contraction.

## 5. Correctness strategy

The initial proof documents are human-checkable.  Once the algorithm stabilizes,
the high-risk algebraic and rounding lemmas should be mirrored in Lean:

- balanced radix packing and unpacking;
- negacyclic reduction;
- fixed-point error composition;
- Gaussian tail bounds and matrix inverse bounds;
- final coefficient reconstruction; and
- recurrence induction.

The C++/Lean boundary will use generated test vectors and serialized certificates;
we will not pretend that unit tests formally verify C++ semantics.

## 6. Release gates

A release may be labelled `proved-paper-baseline` only when:

- every blocker in the proof ledger is complete;
- the source-policy check finds no forbidden bigint dependency;
- sanitizer, deterministic, property, and oracle tests pass;
- a clean build regenerates the constant and recurrence certificates; and
- an independent reviewer can trace every recursive multiplication call and every
  numerical error term from source code to the final theorem.
