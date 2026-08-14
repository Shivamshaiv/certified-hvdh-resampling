# Audit of the supplied explicit-additive-constant report

Status date: 2026-08-14.

The user supplied the text file
`provable-nlogn-mul-explicit-A-v0.2.0-PROOF-REPORT.txt`, SHA-256
`df7584deb216c839c7acc66c84b3263c7ad83ae6a58213ebaaf469bd6b9b462f`.
It names commit `6022d47f2843605b3ba036c541dc73f43e6c85e3` and an
`explicit-A` bundle, but neither that object nor that bundle is present in the
workspace, the previously supplied development bundle, or the public origin.
The separate development bundle
`C:\Users\patel\Downloads\provable-nlogn-mul-dev.bundle` was itself verified
with `git bundle verify`; its complete head is `efcf180808e95e7434e5969d66f625a3d6e97ab6`,
not the reported explicit-A commit.  Thus “unavailable” below refers only to
the named explicit-A source, not to the inspected development bundle.
Source-dependent claims therefore remain `UNVERIFIED`; only the arithmetic in
the report is audited here.

## Verified arithmetic

The reported ledger sum is exact:

```text
1152 + 768 + 2 + 128 + 1 + 1 + 1 = 2053.
```

Consequently, conditional on the report's uninspected `PNM-TM-v1` primitive
budgets,

```text
A = 2053 * 2^4096 < 2^4108,
A / 2^4108 = 2053/4096.
```

The HvdH paper-profile contraction also checks exactly:

```text
rho = 3456/3457 < 4999/5000,
```

with cross-product margin `1543`.

## Immediate tighter induction constant

The report rounds `rho` upward and closes the induction with `5000*A`.  Keeping
the exact contraction gives

```text
1/(1-rho) = 3457,
C >= max(B, 3457*A).
```

This is only `69.14%` of the reported `5000*A` envelope.  The exact integer
`3457*A` has 1240 decimal digits, begins

```text
7412258701331935646695347865304951617158
```

and ends

```text
7587401321836225895932384414385890656256.
```

This tightening is algebraic; it does not discharge a primitive budget.

## What the number does not prove

The report explicitly leaves source-to-multitape refinement and a production
theorem-profile recursive dispatcher open.  This repository now has a separate
finite `theorem_profile=false` nested witness, which does not discharge that
reported blocker.  In addition, the base constant

```text
B = max_(2 <= n < n0) T(n)/(n log2 n)
```

is not numerically supplied.  Therefore `A`, `5000*A`, and the tighter
`3457*A` are not unconditional global constants for the compiled program.
The choices `2^4096`, Toom arity `2^520`, threshold `2^1100`, and the grouped
coefficient `2053` are conditional engineering envelopes, not known optimal
constants.

The contraction `3456/3457`, its `4999/5000` relaxation, and factor `5000` are
already present in Harvey--van der Hoeven's Corollary 5.5/Theorem 1.1 proof.
The safe novelty boundary is only that no earlier source was located which
turns the additive `O(1)` there into a named, replayable numeric primitive
ledger.  The unavailable source prevents making even that claim for the
reported implementation here.
