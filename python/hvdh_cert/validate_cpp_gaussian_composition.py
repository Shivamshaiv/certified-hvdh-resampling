"""Independent Arb replay of the complete residual-certified 1-D Gaussian B map.

The C++ emitter supplies exact dyadic inputs, fixed-point outputs, and integer
certificates.  This module does not import either Python solver implementation.
It reconstructs ``Pt``, ``C``, the infinite normalized matrix ``N``, a dense
Arb enclosure of ``N^-1``, the exact factor ``1/2``, the exact transcendental
``D0`` weights, and ``Ps^-1`` directly from the emitted integer parameters.

This is finite cross-language evidence for five deterministic cases.  It is
not a source-level proof, a uniform LU-success theorem, or an integer
multiplication implementation.
"""

from __future__ import annotations

import argparse
from fractions import Fraction
import json
from math import gcd
import subprocess
import threading
from typing import Any, Sequence


PINNED_PYTHON_FLINT_VERSION = "0.9.0"
PINNED_FLINT_VERSION = "3.6.0"
DEFAULT_WORK_PRECISION = 448
DEFAULT_DENSE_HALF_WIDTH = 16

try:
    import flint as _flint
    from flint import acb, acb_mat, arb, ctx, fmpq
except ImportError:  # Keep exact-only discovery importable without the backend.
    _flint = None
    acb = acb_mat = arb = ctx = fmpq = None


class ReplayFailure(ArithmeticError):
    """A composition record failed an exact or directed-Arb replay check."""


_CONTEXT_LOCK = threading.RLock()

_TOP_KEYS = {
    "schema",
    "schema_version",
    "norm",
    "fixed_point_encoding",
    "operator_order",
    "cases",
}
_CASE_KEYS = {
    "name",
    "profile",
    "source",
    "target",
    "alpha",
    "precision",
    "band_width",
    "d0_scale_exponent",
    "seed",
    "radius_budget_units",
    "nearest_quotients",
    "centered_remainders",
    "input",
    "normalized_rhs",
    "normalized_candidate",
    "retained_coefficients",
    "diagonal_weights",
    "output",
    "certificate",
}
_CERTIFICATE_KEYS = {
    "parameter_certificate_holds",
    "residual_inverse_used",
    "inverse_solution_certificate_holds",
    "inverse_tail_certificate_holds",
    "half_candidate_in_unit_disk",
    "diagonal_weight_certificate_holds",
    "map_norm_certificate_holds",
    "all_outputs_in_unit_disk",
    "output_error_strict",
    "inverse_solution_error_units",
    "half_inverse_error_units",
    "half_candidate_norm_units",
    "maximum_diagonal_weight_units",
    "maximum_diagonal_weight_error_units",
    "map_norm_upper_units",
    "e_error_units",
    "j_error_units",
    "d_error_units",
    "output_error_units",
    "normalized",
}
_NORMALIZED_KEYS = {
    "method",
    "accepted",
    "relaxed_domain_holds",
    "published_neumann_domain_holds",
    "q_below_one",
    "q_below_half",
    "residual_postcondition_holds",
    "radius_budget_holds",
    "retained_row_sum_units",
    "retained_coefficient_error_units",
    "omitted_tail_units",
    "matrix_error_units",
    "q_upper_units",
    "residual_units",
    "candidate_norm_units",
    "full_residual_units",
    "solution_error_units",
    "radius_budget_units",
    "candidate_setup_operations",
    "candidate_setup_count",
    "candidate_setup_succeeded",
    "candidate_setup_reused",
    "candidate_rhs_operations",
    "candidate_rhs_solve_count",
    "cumulative_candidate_rhs_operations",
}
_COMPLEX_KEYS = {"real_scaled", "imag_scaled"}
_COEFFICIENT_KEYS = {"row", "displacement", "column", "scaled"}
_OPERATOR_ORDER = ["Pt", "C", "N_inverse_half", "D0", "Ps_inverse"]


def _require(condition: bool, message: str) -> None:
    if not condition:
        raise ReplayFailure(message)


def _require_backend() -> None:
    _require(_flint is not None, "python-flint is required for composition replay")
    _require(
        _flint.__version__ == PINNED_PYTHON_FLINT_VERSION,
        f"expected python-flint {PINNED_PYTHON_FLINT_VERSION}, "
        f"found {_flint.__version__}",
    )
    _require(
        _flint.__FLINT_VERSION__ == PINNED_FLINT_VERSION,
        f"expected FLINT {PINNED_FLINT_VERSION}, found {_flint.__FLINT_VERSION__}",
    )


def _require_keys(value: Any, expected: set[str], name: str) -> dict[str, Any]:
    _require(isinstance(value, dict), f"{name} must be an object")
    actual = set(value)
    _require(
        actual == expected,
        f"{name} key mismatch: missing={sorted(expected - actual)}, "
        f"extra={sorted(actual - expected)}",
    )
    return value


def _exact_int(value: Any, name: str) -> int:
    _require(type(value) is int, f"{name} must be a JSON integer")
    return value


def _boolean(value: Any, name: str) -> bool:
    _require(type(value) is bool, f"{name} must be a JSON boolean")
    return value


def _decimal_int(value: Any, name: str, *, unsigned: bool = False) -> int:
    _require(isinstance(value, str) and value, f"{name} must be a decimal string")
    negative = value.startswith("-")
    digits = value[1:] if negative else value
    _require(digits.isdigit(), f"{name} is not a canonical decimal integer")
    _require(digits == "0" or not digits.startswith("0"), f"{name} has leading zeroes")
    _require(value != "-0", f"{name} uses negative zero")
    _require(not unsigned or not negative, f"{name} must be nonnegative")
    return int(value)


def _complex_vector(
    value: Any, name: str, length: int
) -> tuple[tuple[int, int], ...]:
    _require(isinstance(value, list) and len(value) == length, f"{name} length mismatch")
    result: list[tuple[int, int]] = []
    for index, coordinate in enumerate(value):
        item_name = f"{name}[{index}]"
        item = _require_keys(coordinate, _COMPLEX_KEYS, item_name)
        result.append(
            (
                _decimal_int(item["real_scaled"], f"{item_name}.real_scaled"),
                _decimal_int(item["imag_scaled"], f"{item_name}.imag_scaled"),
            )
        )
    return tuple(result)


def _ceil_div(numerator: int, denominator: int) -> int:
    _require(numerator >= 0 and denominator > 0, "invalid nonnegative ceiling division")
    return (numerator + denominator - 1) // denominator


def _truncate_toward_zero(numerator: int, denominator: int) -> int:
    _require(denominator > 0, "invalid truncation denominator")
    magnitude = abs(numerator) // denominator
    return -magnitude if numerator < 0 else magnitude


def _deterministic_input(
    precision: int, seed: int, length: int
) -> tuple[tuple[int, int], ...]:
    mask = (1 << 64) - 1
    scale = 1 << (precision - 9)
    result: list[tuple[int, int]] = []
    for _ in range(length):
        seed = (seed * 6364136223846793005 + 1442695040888963407) & mask
        real = ((seed >> 32) % 15) - 7
        seed = (seed * 6364136223846793005 + 1442695040888963407) & mask
        imaginary = ((seed >> 32) % 15) - 7
        result.append((real * scale, imaginary * scale))
    return tuple(result)


def _index_plan(s: int, t: int) -> tuple[tuple[int, ...], tuple[int, ...]]:
    quotients = tuple((2 * t * index + s) // (2 * s) for index in range(s))
    centered = tuple(t * index - s * quotients[index] for index in range(s))
    return quotients, centered


def _apply_pt(
    values: tuple[tuple[int, int], ...], s: int, t: int
) -> tuple[tuple[int, int], ...]:
    _require(len(values) == t, "Pt input length mismatch")
    return tuple(values[(-s * index) % t] for index in range(t))


def _apply_ps_inverse(
    values: Sequence[Any], s: int, t: int
) -> tuple[Any, ...]:
    _require(len(values) == s, "Ps inverse input length mismatch")
    result: list[Any | None] = [None] * s
    for source, value in enumerate(values):
        label = (t * source) % s
        _require(result[label] is None, "Ps inverse labels are not a bijection")
        result[label] = value
    _require(all(value is not None for value in result), "Ps inverse left a missing label")
    return tuple(result)


def _as_arb(value: Fraction | int) -> Any:
    rational = Fraction(value)
    return arb(fmpq(rational.numerator, rational.denominator))


def _as_acb(value: tuple[Fraction, Fraction]) -> Any:
    return acb(_as_arb(value[0]), _as_arb(value[1]))


def _dyadic_fraction(value: Any) -> Fraction:
    _require(value.is_exact() and value.is_finite(), "expected an exact finite Arb endpoint")
    mantissa, exponent = value.man_exp()
    mantissa = int(mantissa)
    exponent = int(exponent)
    if exponent >= 0:
        return Fraction(mantissa << exponent)
    return Fraction(mantissa, 1 << (-exponent))


def _abs_upper(value: Any) -> Fraction:
    return _dyadic_fraction(value.abs_upper())


def _coefficient_ball(
    *, s: int, t: int, alpha: int, centered: tuple[int, ...], row: int, displacement: int
) -> Any:
    column = (row + displacement) % s
    first = t * displacement + centered[row]
    numerator = alpha * alpha * (first * first - centered[column] ** 2)
    _require(numerator > 0, "normalized Gaussian coefficient is not decaying")
    return (-arb.pi() * _as_arb(Fraction(numerator, s * s))).exp()


def _tail_ball(*, s: int, t: int, alpha: int, width: int) -> Any:
    two_width_plus_one = 2 * width + 1
    first_argument = Fraction(
        alpha
        * alpha
        * (t * t * two_width_plus_one * two_width_plus_one - s * s),
        4 * s * s,
    )
    ratio_argument = Fraction(
        alpha * alpha * t * t * two_width_plus_one,
        s * s,
    )
    _require(first_argument > 0 and ratio_argument > 0, "invalid tail exponent")
    first = (-arb.pi() * _as_arb(first_argument)).exp()
    ratio = (-arb.pi() * _as_arb(ratio_argument)).exp()
    denominator = 1 - ratio
    _require(
        denominator.is_finite() and denominator.lower() > 0,
        "Arb could not certify the Gaussian-tail denominator",
    )
    return 2 * first / denominator


def _diagonal_weight_ball(
    *, s: int, alpha: int, centered_numerator: int, sigma: int
) -> Any:
    exponent = Fraction(
        alpha * alpha * centered_numerator * centered_numerator,
        s * s,
    )
    return (arb.pi() * _as_arb(exponent)).exp() / (1 << sigma)


def _parse_coefficients(
    value: Any, *, name: str, s: int, width: int
) -> tuple[tuple[int, int, int, int], ...]:
    _require(isinstance(value, list), f"{name} must be a list")
    result: list[tuple[int, int, int, int]] = []
    seen: set[tuple[int, int]] = set()
    for index, raw in enumerate(value):
        item_name = f"{name}[{index}]"
        item = _require_keys(raw, _COEFFICIENT_KEYS, item_name)
        row = _exact_int(item["row"], f"{item_name}.row")
        displacement = _exact_int(item["displacement"], f"{item_name}.displacement")
        column = _exact_int(item["column"], f"{item_name}.column")
        scaled = _decimal_int(item["scaled"], f"{item_name}.scaled", unsigned=True)
        _require(0 <= row < s, f"{item_name}.row is outside the matrix")
        _require(
            displacement != 0 and abs(displacement) <= width,
            f"{item_name}.displacement is outside the retained band",
        )
        _require(column == (row + displacement) % s, f"{item_name}.column mismatch")
        _require((row, displacement) not in seen, f"{item_name} duplicates a coordinate")
        seen.add((row, displacement))
        result.append((row, displacement, column, scaled))
    expected = {
        (row, displacement)
        for row in range(s)
        for displacement in range(-width, width + 1)
        if displacement != 0
    }
    _require(seen == expected, f"{name} is not the complete retained band")
    return tuple(result)


def _replay_normalized_certificate(
    *,
    case_name: str,
    s: int,
    t: int,
    alpha: int,
    precision: int,
    width: int,
    radius_budget: int,
    rhs: tuple[tuple[int, int], ...],
    candidate: tuple[tuple[int, int], ...],
    coefficients: tuple[tuple[int, int, int, int], ...],
    normalized: dict[str, Any],
) -> dict[str, int]:
    one = 1 << precision
    by_row: list[list[tuple[int, int]]] = [[] for _ in range(s)]
    for row, _displacement, column, scaled in coefficients:
        by_row[row].append((column, scaled))
    retained_row_sum = max(
        (sum(scaled for _column, scaled in row) for row in by_row),
        default=0,
    )
    retained_error = 4 * width
    omitted_tail = _decimal_int(
        normalized["omitted_tail_units"],
        f"{case_name}.certificate.normalized.omitted_tail_units",
        unsigned=True,
    )
    matrix_error = retained_error + omitted_tail
    q_upper = retained_row_sum + matrix_error

    residual = 0
    for row in range(s):
        real = rhs[row][0] * one - candidate[row][0] * one
        imaginary = rhs[row][1] * one - candidate[row][1] * one
        for column, scaled in by_row[row]:
            real -= scaled * candidate[column][0]
            imaginary -= scaled * candidate[column][1]
        residual = max(residual, abs(real) + abs(imaginary))
    candidate_norm = max(abs(real) + abs(imaginary) for real, imaginary in candidate)
    full_residual = residual + matrix_error * candidate_norm
    _require(q_upper < one, f"{case_name}: reconstructed q is not below one")
    solution_error = _ceil_div(full_residual, one - q_upper)

    expected = {
        "retained_row_sum_units": retained_row_sum,
        "retained_coefficient_error_units": retained_error,
        "omitted_tail_units": omitted_tail,
        "matrix_error_units": matrix_error,
        "q_upper_units": q_upper,
        "residual_units": residual,
        "candidate_norm_units": candidate_norm,
        "full_residual_units": full_residual,
        "solution_error_units": solution_error,
        "radius_budget_units": radius_budget,
    }
    for field, expected_value in expected.items():
        actual = _decimal_int(
            normalized[field], f"{case_name}.certificate.normalized.{field}", unsigned=True
        )
        _require(
            actual == expected_value,
            f"{case_name}: {field} mismatch: reported {actual}, replayed {expected_value}",
        )

    relaxed = (
        precision > 100
        and s >= 2
        and s < t
        and alpha >= 2
        and gcd(s, t) == 1
        and 0 <= width <= (s - 1) // 2
        and t < one
        and alpha * alpha * (t - s) >= s
    )
    published = (
        relaxed
        and alpha * alpha < precision
        and alpha**4 * (t - s) > precision * s
    )
    expected_flags = {
        "accepted": solution_error <= radius_budget,
        "relaxed_domain_holds": relaxed,
        "published_neumann_domain_holds": published,
        "q_below_one": q_upper < one,
        "q_below_half": 2 * q_upper < one,
        "residual_postcondition_holds": True,
        "radius_budget_holds": solution_error <= radius_budget,
    }
    _require(
        normalized["method"] == "banded_woodbury_lu",
        f"{case_name}: unexpected normalized candidate method",
    )
    for field, expected_value in expected_flags.items():
        actual = _boolean(normalized[field], f"{case_name}.certificate.normalized.{field}")
        _require(actual is expected_value, f"{case_name}: normalized flag {field} mismatch")
    _require(expected_flags["accepted"], f"{case_name}: normalized certificate rejected")

    setup_operations = _exact_int(
        normalized["candidate_setup_operations"],
        f"{case_name}.certificate.normalized.candidate_setup_operations",
    )
    rhs_operations = _exact_int(
        normalized["candidate_rhs_operations"],
        f"{case_name}.certificate.normalized.candidate_rhs_operations",
    )
    cumulative_rhs = _exact_int(
        normalized["cumulative_candidate_rhs_operations"],
        f"{case_name}.certificate.normalized.cumulative_candidate_rhs_operations",
    )
    _require(setup_operations >= 0, f"{case_name}: negative setup operation count")
    _require(rhs_operations > 0, f"{case_name}: empty prepared RHS solve")
    _require(cumulative_rhs == rhs_operations, f"{case_name}: cumulative RHS count mismatch")
    _require(
        _exact_int(normalized["candidate_setup_count"], f"{case_name}.setup_count") == 1,
        f"{case_name}: setup was not performed exactly once",
    )
    _require(
        _boolean(normalized["candidate_setup_succeeded"], f"{case_name}.setup_succeeded"),
        f"{case_name}: prepared setup did not succeed",
    )
    _require(
        not _boolean(normalized["candidate_setup_reused"], f"{case_name}.setup_reused"),
        f"{case_name}: one-RHS emitter unexpectedly reports setup reuse",
    )
    _require(
        _exact_int(normalized["candidate_rhs_solve_count"], f"{case_name}.rhs_solve_count")
        == 1,
        f"{case_name}: unexpected prepared RHS solve count",
    )
    return expected


def _fixed_point_composition_replay(
    *,
    case_name: str,
    precision: int,
    s: int,
    t: int,
    candidate: tuple[tuple[int, int], ...],
    weights: tuple[tuple[int, int], ...],
    output: tuple[tuple[int, int], ...],
) -> tuple[tuple[int, int], ...]:
    one = 1 << precision
    weighted: list[tuple[int, int]] = []
    for index, ((real, imaginary), (weight_real, weight_imaginary)) in enumerate(
        zip(candidate, weights, strict=True)
    ):
        _require(weight_imaginary == 0, f"{case_name}: D0[{index}] is not real")
        _require(weight_real >= 0, f"{case_name}: D0[{index}] is negative")
        half_real = _truncate_toward_zero(real, 2)
        half_imaginary = _truncate_toward_zero(imaginary, 2)
        weighted.append(
            (
                _truncate_toward_zero(weight_real * half_real, one),
                _truncate_toward_zero(weight_real * half_imaginary, one),
            )
        )
    replayed = _apply_ps_inverse(weighted, s, t)
    _require(replayed == output, f"{case_name}: exact half/D0/Ps-inverse replay mismatch")
    return replayed


def _arb_full_composition(
    *,
    case_name: str,
    s: int,
    t: int,
    alpha: int,
    precision: int,
    width: int,
    dense_width: int,
    centered: tuple[int, ...],
    rhs: tuple[tuple[int, int], ...],
    coefficients: tuple[tuple[int, int, int, int], ...],
    weights: tuple[tuple[int, int], ...],
    output: tuple[tuple[int, int], ...],
    exact: dict[str, int],
    output_error_units: int,
) -> dict[str, Any]:
    _require(dense_width > width, f"{case_name}: dense width must exceed band width")
    one = 1 << precision

    coefficient_by_coordinate = {
        (row, displacement): scaled
        for row, displacement, _column, scaled in coefficients
    }
    for coordinate, scaled in sorted(coefficient_by_coordinate.items()):
        row, displacement = coordinate
        exact_coefficient = _coefficient_ball(
            s=s,
            t=t,
            alpha=alpha,
            centered=centered,
            row=row,
            displacement=displacement,
        )
        approximation = _as_arb(Fraction(scaled, one))
        _require(
            _abs_upper(exact_coefficient - approximation) < Fraction(2, one),
            f"{case_name}: retained coefficient {coordinate} exceeds two ULPs",
        )

    reported_tail = Fraction(exact["omitted_tail_units"], one)
    _require(
        _abs_upper(_tail_ball(s=s, t=t, alpha=alpha, width=width)) <= reported_tail,
        f"{case_name}: emitted omitted-tail integer misses the analytic tail",
    )

    far_tail = _abs_upper(
        _tail_ball(s=s, t=t, alpha=alpha, width=dense_width)
    )
    rows: list[list[Any]] = [
        [acb(int(row == column)) for column in range(s)] for row in range(s)
    ]
    maximum_full_row = Fraction(0)
    maximum_omitted_row = Fraction(0)
    for row in range(s):
        full_row = arb(0)
        omitted_row = arb(0)
        for displacement in range(-dense_width, dense_width + 1):
            if displacement == 0:
                continue
            coefficient = _coefficient_ball(
                s=s,
                t=t,
                alpha=alpha,
                centered=centered,
                row=row,
                displacement=displacement,
            )
            rows[row][(row + displacement) % s] += coefficient
            full_row += coefficient
            if abs(displacement) > width:
                omitted_row += coefficient
        maximum_full_row = max(maximum_full_row, _abs_upper(full_row) + far_tail)
        maximum_omitted_row = max(
            maximum_omitted_row, _abs_upper(omitted_row) + far_tail
        )
        # Every exact omitted entry is nonnegative and no larger than the full
        # omitted row tail.  Giving each entry the full symmetric uncertainty
        # is conservative and avoids assuming a residue-allocation formula.
        uncertainty = arb(0, _as_arb(far_tail))
        for column in range(s):
            rows[row][column] += acb(uncertainty)

    _require(
        maximum_omitted_row <= reported_tail,
        f"{case_name}: explicit omitted rows exceed the emitted tail",
    )
    _require(
        maximum_full_row <= Fraction(exact["q_upper_units"], one),
        f"{case_name}: explicit full N-I row norm exceeds emitted q",
    )

    matrix = acb_mat(rows)
    rhs_column = acb_mat(
        [
            [_as_acb((Fraction(real, one), Fraction(imaginary, one)))]
            for real, imaginary in rhs
        ]
    )
    try:
        solution = matrix.solve(rhs_column)
    except ZeroDivisionError as error:
        raise ReplayFailure(f"{case_name}: Arb could not certify N invertible") from error
    residual = matrix * solution - rhs_column
    _require(
        all(residual[index, 0].contains(0) for index in range(s)),
        f"{case_name}: dense Arb solve residual does not contain zero",
    )

    sigma = 2 * alpha * alpha - 2
    exact_diagonal: list[Any] = []
    for index, (scaled, imaginary) in enumerate(weights):
        _require(imaginary == 0 and scaled >= 0, f"{case_name}: malformed D0[{index}]")
        exact_weight = _diagonal_weight_ball(
            s=s,
            alpha=alpha,
            centered_numerator=centered[index],
            sigma=sigma,
        )
        _require(
            _abs_upper(exact_weight - _as_arb(Fraction(scaled, one)))
            < Fraction(2, one),
            f"{case_name}: D0[{index}] exceeds two ULPs",
        )
        exact_diagonal.append(exact_weight)

    before_ps = tuple(
        exact_diagonal[index] * solution[index, 0] / 2 for index in range(s)
    )
    ideal = _apply_ps_inverse(before_ps, s, t)
    error_radius = Fraction(output_error_units, one)
    maximum_l1 = Fraction(0)
    for index, ((real, imaginary), ideal_coordinate) in enumerate(
        zip(output, ideal, strict=True)
    ):
        midpoint = _as_acb((Fraction(real, one), Fraction(imaginary, one)))
        difference = ideal_coordinate - midpoint
        l1_upper = _abs_upper(difference.real) + _abs_upper(difference.imag)
        maximum_l1 = max(maximum_l1, l1_upper)
        _require(
            l1_upper < error_radius,
            f"{case_name}: ideal B output leaves the strict L1 ULP ball at {index}",
        )
        box = acb(
            _as_arb(Fraction(real, one)) + arb(0, _as_arb(error_radius)),
            _as_arb(Fraction(imaginary, one)) + arb(0, _as_arb(error_radius)),
        )
        _require(
            box.contains(ideal_coordinate),
            f"{case_name}: ideal B output leaves the C++ ULP box at {index}",
        )

    return {
        "maximum_l1_error_over_ulp": {
            "numerator": str(maximum_l1.numerator * one),
            "denominator": str(maximum_l1.denominator),
        },
        "explicit_dense_half_width": dense_width,
        "solution_coordinates": s,
    }


def _validate_case(case_value: Any, *, dense_width: int) -> dict[str, Any]:
    case = _require_keys(case_value, _CASE_KEYS, "case")
    name = case["name"]
    _require(isinstance(name, str) and name, "case.name must be a nonempty string")
    profile = case["profile"]
    _require(
        profile in {"relaxed_only", "strong_domain", "even_s"},
        f"{name}: unknown profile",
    )
    s = _exact_int(case["source"], f"{name}.source")
    t = _exact_int(case["target"], f"{name}.target")
    alpha = _exact_int(case["alpha"], f"{name}.alpha")
    precision = _exact_int(case["precision"], f"{name}.precision")
    width = _exact_int(case["band_width"], f"{name}.band_width")
    sigma = _exact_int(case["d0_scale_exponent"], f"{name}.d0_scale_exponent")
    seed = _decimal_int(case["seed"], f"{name}.seed", unsigned=True)
    radius_budget = _decimal_int(
        case["radius_budget_units"], f"{name}.radius_budget_units", unsigned=True
    )
    _require(
        precision > 100
        and s >= 2
        and s < t
        and alpha >= 2
        and gcd(s, t) == 1
        and 0 <= width <= (s - 1) // 2,
        f"{name}: parameters leave the residual-certified domain",
    )
    _require(sigma == 2 * alpha * alpha - 2, f"{name}: D0 scale exponent mismatch")
    one = 1 << precision

    quotients, centered = _index_plan(s, t)
    raw_quotients = case["nearest_quotients"]
    _require(
        isinstance(raw_quotients, list) and len(raw_quotients) == s,
        f"{name}.nearest_quotients length mismatch",
    )
    emitted_quotients = tuple(
        _exact_int(value, f"{name}.nearest_quotients[{index}]")
        for index, value in enumerate(raw_quotients)
    )
    _require(emitted_quotients == quotients, f"{name}: nearest-quotient plan mismatch")
    raw_centered = case["centered_remainders"]
    _require(
        isinstance(raw_centered, list) and len(raw_centered) == s,
        f"{name}.centered_remainders length mismatch",
    )
    emitted_centered = tuple(
        _decimal_int(value, f"{name}.centered_remainders[{index}]")
        for index, value in enumerate(raw_centered)
    )
    _require(emitted_centered == centered, f"{name}: centered-remainder plan mismatch")
    if s % 2 == 0:
        _require(
            centered[s // 2] == -(s // 2),
            f"{name}: even-s exact tie is not rounded upward",
        )

    input_values = _complex_vector(case["input"], f"{name}.input", t)
    _require(
        input_values == _deterministic_input(precision, seed, t),
        f"{name}: deterministic input seed replay mismatch",
    )
    _require(
        all(real * real + imaginary * imaginary <= one * one for real, imaginary in input_values),
        f"{name}: input leaves the closed unit disk",
    )
    pt = _apply_pt(input_values, s, t)
    rhs = tuple(pt[quotient] for quotient in quotients)
    emitted_rhs = _complex_vector(case["normalized_rhs"], f"{name}.normalized_rhs", s)
    _require(rhs == emitted_rhs, f"{name}: Pt/C reconstruction mismatch")
    candidate = _complex_vector(
        case["normalized_candidate"], f"{name}.normalized_candidate", s
    )
    coefficients = _parse_coefficients(
        case["retained_coefficients"],
        name=f"{name}.retained_coefficients",
        s=s,
        width=width,
    )
    weights = _complex_vector(case["diagonal_weights"], f"{name}.diagonal_weights", s)
    output = _complex_vector(case["output"], f"{name}.output", s)

    certificate = _require_keys(
        case["certificate"], _CERTIFICATE_KEYS, f"{name}.certificate"
    )
    normalized = _require_keys(
        certificate["normalized"], _NORMALIZED_KEYS, f"{name}.certificate.normalized"
    )
    exact = _replay_normalized_certificate(
        case_name=name,
        s=s,
        t=t,
        alpha=alpha,
        precision=precision,
        width=width,
        radius_budget=radius_budget,
        rhs=rhs,
        candidate=candidate,
        coefficients=coefficients,
        normalized=normalized,
    )
    _require(
        _decimal_int(
            normalized["radius_budget_units"],
            f"{name}.certificate.normalized.radius_budget_units",
            unsigned=True,
        )
        == radius_budget,
        f"{name}: outer and normalized radius budgets differ",
    )

    required_true = {
        "parameter_certificate_holds",
        "residual_inverse_used",
        "inverse_solution_certificate_holds",
        "inverse_tail_certificate_holds",
        "half_candidate_in_unit_disk",
        "diagonal_weight_certificate_holds",
        "map_norm_certificate_holds",
        "all_outputs_in_unit_disk",
        "output_error_strict",
    }
    for field in required_true:
        _require(
            _boolean(certificate[field], f"{name}.certificate.{field}"),
            f"{name}: required composition flag {field} is false",
        )

    solution_error = exact["solution_error_units"]
    half_error = _ceil_div(solution_error, 2) + 1
    maximum_weight = max(real for real, imaginary in weights if imaginary == 0)
    half_norm = max(
        abs(_truncate_toward_zero(real, 2))
        + abs(_truncate_toward_zero(imaginary, 2))
        for real, imaginary in candidate
    )
    diagonal_error = 2
    diagonal_upper = maximum_weight + diagonal_error
    map_norm = _ceil_div(
        diagonal_upper * one,
        2 * (one - exact["q_upper_units"]),
    )
    integer_fields = {
        "inverse_solution_error_units": solution_error,
        "half_inverse_error_units": half_error,
        "half_candidate_norm_units": half_norm,
        "maximum_diagonal_weight_units": maximum_weight,
        "maximum_diagonal_weight_error_units": diagonal_error,
        "map_norm_upper_units": map_norm,
        "e_error_units": exact["matrix_error_units"],
        "j_error_units": half_error,
        "d_error_units": 4,
        "output_error_units": half_error + 4,
    }
    for field, expected_value in integer_fields.items():
        actual = _decimal_int(
            certificate[field], f"{name}.certificate.{field}", unsigned=True
        )
        _require(
            actual == expected_value,
            f"{name}: composition integer {field} mismatch: "
            f"reported {actual}, replayed {expected_value}",
        )
    _require(diagonal_upper <= one, f"{name}: D0 interval leaves the unit disk")
    _require(map_norm <= one, f"{name}: reconstructed B norm exceeds one")
    _require(
        integer_fields["output_error_units"] < precision * precision,
        f"{name}: residual composition misses the published p^2 envelope",
    )
    _require(
        all(real * real + imaginary * imaginary <= one * one for real, imaginary in output),
        f"{name}: output leaves the closed unit disk",
    )

    _fixed_point_composition_replay(
        case_name=name,
        precision=precision,
        s=s,
        t=t,
        candidate=candidate,
        weights=weights,
        output=output,
    )
    arb_summary = _arb_full_composition(
        case_name=name,
        s=s,
        t=t,
        alpha=alpha,
        precision=precision,
        width=width,
        dense_width=dense_width,
        centered=centered,
        rhs=rhs,
        coefficients=coefficients,
        weights=weights,
        output=output,
        exact=exact,
        output_error_units=integer_fields["output_error_units"],
    )
    return {
        "name": name,
        "profile": profile,
        "source": s,
        "target": t,
        "band_width": width,
        "retained_coefficient_checks": len(coefficients),
        "diagonal_weight_checks": len(weights),
        "output_error_units": integer_fields["output_error_units"],
        **arb_summary,
    }


def validate_record(
    record_value: Any,
    *,
    work_precision: int = DEFAULT_WORK_PRECISION,
    dense_width: int = DEFAULT_DENSE_HALF_WIDTH,
) -> dict[str, Any]:
    """Validate a complete emitter record and return a compact JSON-safe summary."""

    _require_backend()
    record = _require_keys(record_value, _TOP_KEYS, "top-level record")
    _require(record["schema"] == "pnm.gaussian-composition-replay", "wrong schema")
    _require(record["schema_version"] == 1, "unsupported schema version")
    _require(record["norm"] == "complex-coordinate-l1", "unexpected norm")
    _require(
        record["fixed_point_encoding"]
        == "signed-decimal-integer-times-2^-precision",
        "unexpected fixed-point encoding",
    )
    _require(record["operator_order"] == _OPERATOR_ORDER, "operator order mismatch")
    cases = record["cases"]
    _require(isinstance(cases, list) and len(cases) == 5, "expected five replay cases")
    _require(work_precision >= 320, "work precision must be at least 320 bits")
    _require(dense_width >= 12, "dense half-width must be at least 12")

    with _CONTEXT_LOCK:
        old_threads = ctx.threads
        try:
            ctx.threads = 1
            with ctx.workprec(work_precision):
                summaries = [
                    _validate_case(case, dense_width=dense_width) for case in cases
                ]
        finally:
            ctx.threads = old_threads

    names = {summary["name"] for summary in summaries}
    _require(
        names
        == {
            "w0_strong",
            "relaxed_only",
            "strong_domain",
            "w2_relaxed",
            "even_s_ties_up",
        },
        "required composition replay cases are missing or renamed",
    )
    profiles = {summary["profile"] for summary in summaries}
    _require(
        profiles == {"relaxed_only", "strong_domain", "even_s"},
        "required domain profiles are missing",
    )
    _require(
        {summary["band_width"] for summary in summaries} == {0, 1, 2, 3},
        "the composition replay does not cover widths 0,1,2,3",
    )
    return {
        "schema_version": 1,
        "status": "COMPUTATIONALLY VERIFIED",
        "scope": "five finite complete 1-D Gaussian B compositions only",
        "backend": "python-flint/Arb dense acb_mat.solve",
        "backend_version": _flint.__version__,
        "flint_version": _flint.__FLINT_VERSION__,
        "work_precision": work_precision,
        "dense_half_width": dense_width,
        "cases": summaries,
    }


def _unique_object(pairs: list[tuple[str, Any]]) -> dict[str, Any]:
    result: dict[str, Any] = {}
    for key, value in pairs:
        if key in result:
            raise ReplayFailure(f"JSON object contains duplicate key {key!r}")
        result[key] = value
    return result


def load_record_from_program(binary: str, runner: str | None = None) -> Any:
    """Run an emitter and parse exactly one duplicate-key-free JSON document."""

    command = [binary] if runner is None else [runner, binary]
    completed = subprocess.run(
        command,
        check=False,
        capture_output=True,
        text=True,
        timeout=180,
    )
    if completed.returncode != 0:
        raise ReplayFailure(
            f"composition emitter exited {completed.returncode}: "
            f"{completed.stderr.strip()}"
        )
    _require(not completed.stderr.strip(), "composition emitter wrote unexpected stderr")
    try:
        return json.loads(completed.stdout, object_pairs_hook=_unique_object)
    except json.JSONDecodeError as error:
        raise ReplayFailure(
            "composition emitter did not produce one valid JSON document"
        ) from error


def main(argv: Sequence[str] | None = None) -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--binary", required=True, help="path to the C++ replay emitter")
    parser.add_argument(
        "--runner",
        help="optional launcher such as wsl.exe; the binary is its single argument",
    )
    parser.add_argument("--work-precision", type=int, default=DEFAULT_WORK_PRECISION)
    parser.add_argument("--dense-width", type=int, default=DEFAULT_DENSE_HALF_WIDTH)
    arguments = parser.parse_args(argv)
    record = load_record_from_program(arguments.binary, arguments.runner)
    summary = validate_record(
        record,
        work_precision=arguments.work_precision,
        dense_width=arguments.dense_width,
    )
    print(json.dumps(summary, indent=2, sort_keys=True))


if __name__ == "__main__":
    main()
