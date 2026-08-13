# Contributing

Every algorithmic pull request should identify:

1. the paper lemma/proposition or a new mathematical specification;
2. the exact fixed-point rounding rule;
3. correctness tests and an independent oracle where feasible;
4. every call to `MultiplicationBackend` and its operand-size bound;
5. nonmultiplicative bit cost, including data movement; and
6. the proof-ledger obligations changed by the patch.

Do not replace a transparent reference primitive with a faster implementation
unless the new implementation carries an equally explicit correctness and cost
argument.  Production dependencies on external bigint libraries are prohibited.
