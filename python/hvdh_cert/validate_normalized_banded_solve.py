"""Independent dense-Arb validation of the normalized banded-solve certificate.

This module deliberately duplicates the normalized matrix, beta, coefficient,
and Gaussian-tail formulas instead of importing their private implementations
from :mod:`hvdh_cert.normalized_banded_solve`.  The only solver symbol it
imports is the public candidate-and-certificate entry point under test.

The oracle is finite but rigorous: it explicitly sums the full normalized
matrix through ``|h| <= 10``, puts an analytic enclosure of every remaining
entry into an Arb radius, and solves the resulting dense interval system at
352-bit precision.  It is an adversarial software cross-check, not an
independent proof of Harvey--van der Hoeven Lemma 4.6 and not an end-to-end
integer multiplier.
"""

from __future__ import annotations

import argparse
from collections import Counter
from dataclasses import dataclass
from fractions import Fraction
import json
from math import gcd
from typing import Any, Iterable, Sequence

import flint as _flint
from flint import acb, acb_mat, arb, ctx, fmpq

from hvdh_cert.normalized_banded_solve import (
    compute_normalized_banded_solve,
)


ORACLE_PRECISION_BITS = 352
SOLVER_PRECISION_BITS = 224
ORACLE_HALF_TRUNCATION = 10

PARAMETER_TRIPLES = (
    (5, 8, Fraction(3, 2)),
    (7, 11, Fraction(3, 2)),
    (8, 13, Fraction(3, 2)),
    (7, 9, Fraction(2)),
    (8, 11, Fraction(2)),
    (9, 13, Fraction(2)),
    (11, 13, Fraction(3)),
    (13, 15, Fraction(3)),
    (17, 20, Fraction(3)),
)

RADIUS_BUDGETS = {
    1: Fraction(1, 1 << 18),
    2: Fraction(1, 1 << 50),
    3: Fraction(1, 1 << 100),
    4: Fraction(1, 1 << 150),
}


@dataclass(frozen=True)
class ValidationCase:
    """One exact deterministic solver/oracle comparison."""

    s: int
    t: int
    alpha: Fraction
    band_width: int
    rhs_name: str
    right_hand_side: tuple[tuple[Fraction, Fraction], ...]
    radius_budget: Fraction

    @property
    def identifier(self) -> tuple[int, int, Fraction, int, str]:
        return self.s, self.t, self.alpha, self.band_width, self.rhs_name

    def summary_dict(self) -> dict[str, Any]:
        return {
            "s": self.s,
            "t": self.t,
            "alpha": str(self.alpha),
            "band_width": self.band_width,
            "rhs": self.rhs_name,
            "radius_budget": str(self.radius_budget),
        }


@dataclass(frozen=True)
class ValidationFailure:
    """A preserved failed comparison or unavailable oracle result."""

    category: str
    case: ValidationCase
    details: dict[str, str]

    def summary_dict(self) -> dict[str, Any]:
        return {
            "category": self.category,
            "case": self.case.summary_dict(),
            "details": self.details,
        }


@dataclass(frozen=True)
class _WorstRatio:
    ratio: Fraction
    case: ValidationCase | None

    def summary_dict(self) -> dict[str, Any] | None:
        if self.case is None:
            return None
        return {
            "approximate_ratio": format(float(self.ratio), ".17g"),
            "case": self.case.summary_dict(),
        }


@dataclass(frozen=True)
class ValidationSummary:
    """Machine-readable aggregate for one deterministic validation run."""

    grid_name: str
    attempted: int
    accepted: int
    dense_solve_successes: int
    box_containment_passes: int
    solution_error_bound_passes: int
    residual_bound_passes: int
    delta_bound_passes: int
    q_bound_passes: int
    accepted_by_width: dict[int, int]
    worst_tail_ratio: _WorstRatio
    worst_solution_error_ratio: _WorstRatio
    worst_q_ratio: _WorstRatio
    failures: tuple[ValidationFailure, ...]

    @property
    def passed(self) -> bool:
        return (
            not self.failures
            and self.attempted == self.accepted
            and self.dense_solve_successes == self.accepted
            and self.box_containment_passes == self.accepted
            and self.solution_error_bound_passes == self.accepted
            and self.residual_bound_passes == self.accepted
            and self.delta_bound_passes == self.accepted
            and self.q_bound_passes == self.accepted
        )

    def summary_dict(self) -> dict[str, Any]:
        failure_counts = Counter(failure.category for failure in self.failures)
        return {
            "schema_version": 1,
            "status": "COMPUTATIONALLY VERIFIED" if self.passed else "FAILED",
            "scope": (
                "finite adversarial validation of the normalized N=I+E solve; "
                "not an end-to-end multiplier or an asymptotic theorem"
            ),
            "grid": self.grid_name,
            "oracle": {
                "backend": "python-flint/Arb dense acb_mat.solve",
                "python_flint_version": _flint.__version__,
                "flint_version": _flint.__FLINT_VERSION__,
                "precision_bits": ORACLE_PRECISION_BITS,
                "explicit_displacements": (
                    f"-{ORACLE_HALF_TRUNCATION}..{ORACLE_HALF_TRUNCATION}"
                ),
                "remaining_displacements": (
                    "enclosed entrywise by an independently evaluated "
                    "analytic full-row tail radius"
                ),
            },
            "solver_precision_bits": SOLVER_PRECISION_BITS,
            "counts": {
                "attempted": self.attempted,
                "accepted": self.accepted,
                "dense_solve_successes": self.dense_solve_successes,
                "box_containment_passes": self.box_containment_passes,
                "solution_error_bound_passes": self.solution_error_bound_passes,
                "residual_bound_passes": self.residual_bound_passes,
                "delta_bound_passes": self.delta_bound_passes,
                "q_bound_passes": self.q_bound_passes,
                "accepted_by_width": {
                    str(width): count
                    for width, count in sorted(self.accepted_by_width.items())
                },
            },
            "worst_ratios": {
                "explicit_omitted_tail_over_certificate_delta": (
                    self.worst_tail_ratio.summary_dict()
                ),
                "candidate_to_dense_oracle_error_over_certificate_error": (
                    self.worst_solution_error_ratio.summary_dict()
                ),
                "explicit_E_norm_over_certificate_q": (
                    self.worst_q_ratio.summary_dict()
                ),
            },
            "failure_counts": dict(sorted(failure_counts.items())),
            "failures": [failure.summary_dict() for failure in self.failures],
        }

    def to_json(self) -> str:
        return json.dumps(self.summary_dict(), indent=2, sort_keys=True)


def _as_arb(value: Fraction | int) -> Any:
    rational = Fraction(value)
    return arb(fmpq(rational.numerator, rational.denominator))


def _dyadic_fraction(value: Any) -> Fraction:
    """Convert an exact finite Arb value to an exact Python fraction."""

    if not value.is_exact() or not value.is_finite():
        raise ArithmeticError("an expected exact finite Arb endpoint was not exact")
    mantissa, exponent = value.man_exp()
    mantissa = int(mantissa)
    exponent = int(exponent)
    if exponent >= 0:
        return Fraction(mantissa << exponent)
    return Fraction(mantissa, 1 << (-exponent))


def _arb_upper(value: Any) -> Fraction:
    return _dyadic_fraction(value.upper())


def _acb_abs_upper(value: Any) -> Fraction:
    return _dyadic_fraction(value.abs_upper())


def _nearest_integer(value: Fraction) -> int:
    """Duplicate the paper's floor(x+1/2) nearest-integer convention."""

    return (2 * value.numerator + value.denominator) // (2 * value.denominator)


def _beta(index: int, s: int, t: int) -> Fraction:
    value = Fraction(t * index, s)
    return value - _nearest_integer(value)


def _coefficient(
    *,
    s: int,
    t: int,
    alpha: Fraction,
    row: int,
    displacement: int,
) -> Any:
    """Evaluate one normalized off-diagonal coefficient independently."""

    exponent_argument = alpha * alpha * (
        (Fraction(t * displacement, s) + _beta(row, s, t)) ** 2
        - _beta((row + displacement) % s, s, t) ** 2
    )
    if exponent_argument <= 0:
        raise ArithmeticError(
            "a normalized coefficient expected to decay had nonpositive exponent"
        )
    return (-arb.pi() * _as_arb(exponent_argument)).exp()


def _independent_tail_upper(
    *,
    s: int,
    t: int,
    alpha: Fraction,
    start: Fraction,
) -> Fraction:
    """Evaluate both Lemma-4.6 Gaussian tail bounds independently."""

    pi_value = arb.pi()
    alpha_square = alpha * alpha
    theta = Fraction(t - s, s)
    start_ball = _as_arb(start)

    weak_a = 2 * pi_value * _as_arb(alpha_square * theta)
    weak_first = (-weak_a * start_ball * start_ball).exp()
    weak_ratio = (-2 * weak_a * start_ball).exp()
    weak_denominator = 1 - weak_ratio
    if not (weak_denominator.lower() > 0):
        raise ArithmeticError("could not certify the weak-tail denominator")
    weak_upper = _arb_upper(2 * weak_first / weak_denominator)

    sharp_c = pi_value * _as_arb(alpha_square * Fraction(t * t, s * s))
    sharp_first = (
        pi_value * _as_arb(alpha_square) / 4
        - sharp_c * start_ball * start_ball
    ).exp()
    sharp_ratio = (-2 * sharp_c * start_ball).exp()
    sharp_denominator = 1 - sharp_ratio
    if not (sharp_denominator.lower() > 0):
        raise ArithmeticError("could not certify the sharp-tail denominator")
    sharp_upper = _arb_upper(2 * sharp_first / sharp_denominator)
    return min(weak_upper, sharp_upper)


def _exact_rhs_cases(
    s: int,
) -> tuple[tuple[str, tuple[tuple[Fraction, Fraction], ...]], ...]:
    basis = tuple(
        (Fraction(int(index == 0)), Fraction(0)) for index in range(s)
    )
    real = tuple(
        (Fraction((3 * index + 1) % 11 - 5, 7), Fraction(0))
        for index in range(s)
    )
    complex_values = tuple(
        (
            Fraction((3 * index + 1) % 11 - 5, 7),
            Fraction(index % 5 - 2, 9),
        )
        for index in range(s)
    )
    return ("basis", basis), ("real", real), ("complex", complex_values)


def full_validation_cases() -> tuple[ValidationCase, ...]:
    """Return the fixed 90-case adversarial grid."""

    cases: list[ValidationCase] = []
    for s, t, alpha in PARAMETER_TRIPLES:
        if gcd(s, t) != 1 or alpha * alpha * Fraction(t - s, s) <= 1:
            raise AssertionError("the fixed validation grid left the certified regime")
        for band_width in range(1, min(4, (s - 1) // 2) + 1):
            for rhs_name, right_hand_side in _exact_rhs_cases(s):
                cases.append(
                    ValidationCase(
                        s=s,
                        t=t,
                        alpha=alpha,
                        band_width=band_width,
                        rhs_name=rhs_name,
                        right_hand_side=right_hand_side,
                        radius_budget=RADIUS_BUDGETS[band_width],
                    )
                )
    result = tuple(cases)
    if len(result) != 90:
        raise AssertionError(f"expected 90 validation cases, constructed {len(result)}")
    return result


_REPRESENTATIVE_IDENTIFIERS = (
    (5, 8, Fraction(3, 2), 1, "basis"),
    (8, 13, Fraction(3, 2), 3, "complex"),
    (8, 11, Fraction(2), 1, "real"),
    (9, 13, Fraction(2), 4, "basis"),
    (11, 13, Fraction(3), 2, "complex"),
    (17, 20, Fraction(3), 4, "real"),
)


def representative_validation_cases() -> tuple[ValidationCase, ...]:
    """Return the six-case cross-section used by the focused unit test."""

    by_identifier = {case.identifier: case for case in full_validation_cases()}
    return tuple(by_identifier[identifier] for identifier in _REPRESENTATIVE_IDENTIFIERS)


def _rhs_balls(case: ValidationCase) -> list[Any]:
    return [acb(_as_arb(real), _as_arb(imag)) for real, imag in case.right_hand_side]


def _finite_normalized_matrix(
    *,
    case: ValidationCase,
    half_width: int,
) -> list[list[Any]]:
    matrix = [
        [acb(int(row == column)) for column in range(case.s)]
        for row in range(case.s)
    ]
    for row in range(case.s):
        for displacement in range(-half_width, half_width + 1):
            if displacement == 0:
                continue
            column = (row + displacement) % case.s
            matrix[row][column] += _coefficient(
                s=case.s,
                t=case.t,
                alpha=case.alpha,
                row=row,
                displacement=displacement,
            )
    return matrix


def _explicit_row_tail_upper(case: ValidationCase) -> Fraction:
    far_upper = _independent_tail_upper(
        s=case.s,
        t=case.t,
        alpha=case.alpha,
        start=Fraction(2 * ORACLE_HALF_TRUNCATION + 1, 2),
    )
    row_bounds: list[Fraction] = []
    for row in range(case.s):
        partial = arb(0)
        for displacement in range(
            -ORACLE_HALF_TRUNCATION,
            ORACLE_HALF_TRUNCATION + 1,
        ):
            if abs(displacement) <= case.band_width:
                continue
            partial += _coefficient(
                s=case.s,
                t=case.t,
                alpha=case.alpha,
                row=row,
                displacement=displacement,
            )
        row_bounds.append(_arb_upper(partial) + far_upper)
    return max(row_bounds)


def _explicit_E_norm_upper(case: ValidationCase) -> Fraction:
    far_upper = _independent_tail_upper(
        s=case.s,
        t=case.t,
        alpha=case.alpha,
        start=Fraction(2 * ORACLE_HALF_TRUNCATION + 1, 2),
    )
    row_bounds: list[Fraction] = []
    for row in range(case.s):
        partial = arb(0)
        for displacement in range(
            -ORACLE_HALF_TRUNCATION,
            ORACLE_HALF_TRUNCATION + 1,
        ):
            if displacement == 0:
                continue
            partial += _coefficient(
                s=case.s,
                t=case.t,
                alpha=case.alpha,
                row=row,
                displacement=displacement,
            )
        row_bounds.append(_arb_upper(partial) + far_upper)
    return max(row_bounds)


def _independent_residual_upper(
    case: ValidationCase,
    candidate: Sequence[Any],
) -> Fraction:
    matrix = _finite_normalized_matrix(
        case=case,
        half_width=case.band_width,
    )
    right_hand_side = _rhs_balls(case)
    coordinate_bounds: list[Fraction] = []
    for row in range(case.s):
        value = right_hand_side[row]
        for column in range(case.s):
            value -= matrix[row][column] * candidate[column]
        coordinate_bounds.append(_acb_abs_upper(value))
    return max(coordinate_bounds)


def _dense_full_solution(case: ValidationCase) -> tuple[Any, ...]:
    matrix = _finite_normalized_matrix(
        case=case,
        half_width=ORACLE_HALF_TRUNCATION,
    )
    far_upper = _independent_tail_upper(
        s=case.s,
        t=case.t,
        alpha=case.alpha,
        start=Fraction(2 * ORACLE_HALF_TRUNCATION + 1, 2),
    )
    # The true omitted contribution to each entry is nonnegative and no larger
    # than the full omitted row sum.  A symmetric radius of that size on every
    # entry is deliberately conservative but contains the infinite matrix.
    entry_tail = arb(0, _as_arb(far_upper))
    for row in range(case.s):
        for column in range(case.s):
            matrix[row][column] += acb(entry_tail)
    right_hand_side = _rhs_balls(case)
    solution = acb_mat(matrix).solve(acb_mat([[value] for value in right_hand_side]))
    result = tuple(solution[index, 0] for index in range(case.s))
    if not all(value.is_finite() for value in result):
        raise ArithmeticError("dense Arb solve returned a nonfinite enclosure")
    return result


def _record_failure(
    failures: list[ValidationFailure],
    *,
    category: str,
    case: ValidationCase,
    **details: Any,
) -> None:
    failures.append(
        ValidationFailure(
            category=category,
            case=case,
            details={name: str(value) for name, value in details.items()},
        )
    )


def _updated_worst(
    current: _WorstRatio,
    ratio: Fraction,
    case: ValidationCase,
) -> _WorstRatio:
    if current.case is None or ratio > current.ratio:
        return _WorstRatio(ratio, case)
    return current


def validate_cases(
    cases: Iterable[ValidationCase],
    *,
    grid_name: str,
) -> ValidationSummary:
    """Validate each case and preserve every failed bound or enclosure."""

    fixed_cases = tuple(cases)
    failures: list[ValidationFailure] = []
    accepted = 0
    dense_successes = 0
    box_passes = 0
    error_passes = 0
    residual_passes = 0
    delta_passes = 0
    q_passes = 0
    accepted_by_width: Counter[int] = Counter()
    worst_tail = _WorstRatio(Fraction(0), None)
    worst_error = _WorstRatio(Fraction(0), None)
    worst_q = _WorstRatio(Fraction(0), None)

    old_threads = ctx.threads
    try:
        ctx.threads = 1
        with ctx.workprec(ORACLE_PRECISION_BITS):
            for case in fixed_cases:
                try:
                    certificate = compute_normalized_banded_solve(
                        case.right_hand_side,
                        t=case.t,
                        alpha=case.alpha,
                        band_width=case.band_width,
                        precision_bits=SOLVER_PRECISION_BITS,
                        radius_budget=case.radius_budget,
                    )
                except Exception as error:  # Preserve the exact failing case.
                    _record_failure(
                        failures,
                        category="solver_exception",
                        case=case,
                        exception_type=type(error).__name__,
                        message=error,
                    )
                    continue
                if not certificate.certificate_is_valid():
                    _record_failure(
                        failures,
                        category="certificate_rejected",
                        case=case,
                        status=certificate.status,
                        solution_error_upper=certificate.solution_error_upper,
                        radius_budget=certificate.radius_budget,
                    )
                    continue

                accepted += 1
                accepted_by_width[case.band_width] += 1

                try:
                    explicit_tail = _explicit_row_tail_upper(case)
                    if explicit_tail <= certificate.delta_upper:
                        delta_passes += 1
                        worst_tail = _updated_worst(
                            worst_tail,
                            explicit_tail / certificate.delta_upper,
                            case,
                        )
                    else:
                        _record_failure(
                            failures,
                            category="delta_bound_failure",
                            case=case,
                            explicit_tail_upper=explicit_tail,
                            certificate_delta_upper=certificate.delta_upper,
                        )

                    explicit_q = _explicit_E_norm_upper(case)
                    if explicit_q <= certificate.q_upper:
                        q_passes += 1
                        worst_q = _updated_worst(
                            worst_q,
                            explicit_q / certificate.q_upper,
                            case,
                        )
                    else:
                        _record_failure(
                            failures,
                            category="q_bound_failure",
                            case=case,
                            explicit_E_norm_upper=explicit_q,
                            certificate_q_upper=certificate.q_upper,
                        )

                    residual = _independent_residual_upper(
                        case,
                        certificate.candidate_points,
                    )
                    if residual <= certificate.residual_norm_upper:
                        residual_passes += 1
                    else:
                        _record_failure(
                            failures,
                            category="residual_bound_failure",
                            case=case,
                            independent_residual_upper=residual,
                            certificate_residual_upper=(
                                certificate.residual_norm_upper
                            ),
                        )
                except Exception as error:
                    _record_failure(
                        failures,
                        category="independent_bound_exception",
                        case=case,
                        exception_type=type(error).__name__,
                        message=error,
                    )

                try:
                    dense_solution = _dense_full_solution(case)
                except Exception as error:
                    _record_failure(
                        failures,
                        category="dense_solve_failure",
                        case=case,
                        exception_type=type(error).__name__,
                        message=error,
                    )
                    continue
                dense_successes += 1

                failed_coordinates = [
                    index
                    for index, (box, oracle) in enumerate(
                        zip(
                            certificate.solution_boxes,
                            dense_solution,
                            strict=True,
                        )
                    )
                    if not box.contains(oracle)
                ]
                if failed_coordinates:
                    _record_failure(
                        failures,
                        category="box_containment_failure",
                        case=case,
                        coordinates=failed_coordinates,
                    )
                else:
                    box_passes += 1

                candidate_error = max(
                    _acb_abs_upper(candidate - oracle)
                    for candidate, oracle in zip(
                        certificate.candidate_points,
                        dense_solution,
                        strict=True,
                    )
                )
                if candidate_error <= certificate.solution_error_upper:
                    error_passes += 1
                    if certificate.solution_error_upper:
                        worst_error = _updated_worst(
                            worst_error,
                            candidate_error / certificate.solution_error_upper,
                            case,
                        )
                else:
                    _record_failure(
                        failures,
                        category="solution_error_bound_failure",
                        case=case,
                        candidate_to_oracle_error_upper=candidate_error,
                        certificate_solution_error_upper=(
                            certificate.solution_error_upper
                        ),
                    )
    finally:
        ctx.threads = old_threads

    return ValidationSummary(
        grid_name=grid_name,
        attempted=len(fixed_cases),
        accepted=accepted,
        dense_solve_successes=dense_successes,
        box_containment_passes=box_passes,
        solution_error_bound_passes=error_passes,
        residual_bound_passes=residual_passes,
        delta_bound_passes=delta_passes,
        q_bound_passes=q_passes,
        accepted_by_width=dict(sorted(accepted_by_width.items())),
        worst_tail_ratio=worst_tail,
        worst_solution_error_ratio=worst_error,
        worst_q_ratio=worst_q,
        failures=tuple(failures),
    )


def run_full_validation() -> ValidationSummary:
    return validate_cases(full_validation_cases(), grid_name="full-90-case-grid")


def run_representative_validation() -> ValidationSummary:
    return validate_cases(
        representative_validation_cases(),
        grid_name="representative-6-case-grid",
    )


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--representative",
        action="store_true",
        help="run the six-case unit-test subset instead of the full 90 cases",
    )
    arguments = parser.parse_args()
    summary = (
        run_representative_validation()
        if arguments.representative
        else run_full_validation()
    )
    print(summary.to_json())
    if not summary.passed:
        raise SystemExit(1)


if __name__ == "__main__":
    main()
