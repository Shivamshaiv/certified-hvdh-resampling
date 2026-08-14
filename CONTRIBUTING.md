# Contributing

Every algorithmic pull request should identify:

1. the paper lemma/proposition or a new mathematical specification;
2. the exact fixed-point rounding rule;
3. correctness tests and an independent oracle where feasible;
4. every call to `MultiplicationBackend` and its operand-size bound;
5. nonmultiplicative bit cost, including data movement; and
6. the proof-ledger obligations changed by the patch.

Changes to the certified resampling path must additionally include:

7. the exact distinction between candidate generation and certificate checks;
8. a regression in which an adversarial candidate is rejected;
9. the full-operator tail and norm inequality used by the checker; and
10. whether the change affects the C++ integer certificate, the Arb
    formulation, the dense oracle, or more than one of these independent paths.

Do not replace a transparent reference primitive with a faster implementation
unless the new implementation carries an equally explicit correctness and cost
argument.  Production dependencies on external bigint libraries are prohibited.

Never turn a finite benchmark into an asymptotic claim, and never broaden the
priority wording without extending the dated literature search record.
