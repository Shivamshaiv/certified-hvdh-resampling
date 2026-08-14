# Lemma 2.12: power-of-two complex roots

The Section 3 implementation only needs roots of order `2r`, with `r` a power of
two.  `power_of_two_root_table` constructs these without a host `sin`, `cos`,
`exp`, or floating-point constant for pi.

Starting from the exact fourth root `i`, it repeatedly applies the half-angle
identities

```text
cos(theta/2) = sqrt((1+cos(theta))/2),
sin(theta/2) = sqrt((1-cos(theta))/2).
```

Every coordinate is maintained as an outward dyadic interval.  Lower endpoints
use floor square roots and upper endpoints use ceil square roots, both supplied by
the backend-routed Newton kernel.  The inner lower endpoints give a primitive
root in the closed unit disk.

All powers are then formed at guard precision by fixed-complex multiplication.
If `E` bounds the primitive-root error in work-precision ULPs, the executable
induction records

```text
error(zeta^j) < j(E+2).
```

Guard precision is increased until this term is below one half of a target ULP.
Truncation toward zero contributes less than `sqrt(2)` target ULPs, so the final
Euclidean error is strictly below two target ULPs, as required by Lemma 2.12.
The trace checks the guard inequality and the unit-disk invariant for every table
entry.
