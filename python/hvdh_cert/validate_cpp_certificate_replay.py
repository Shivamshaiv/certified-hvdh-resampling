"""Independent Arb replay of exact C++ normalized-inverse certificates.

The C++ executable emits only integer/dyadic data.  This module does not call
the C++ solver through a language binding and does not reuse its coefficient
table internally.  It reconstructs the transcendental normalized Gaussian
operator with pinned python-flint/Arb, checks every emitted fixed-point
coefficient, replays all integer certificate identities, encloses the infinite
operator tail, and verifies the emitted solution box against a dense Arb solve.

This is finite cross-language evidence for four deterministic cases.  It is not
a source-level proof, a uniform stability theorem, or an end-to-end multiplier.
"""

from __future__ import annotations

import argparse
from fractions import Fraction
import json
import subprocess
from typing import Any, Sequence

from flint import acb, acb_mat, arb, ctx

from hvdh_cert.gaussian_resampling import (
    _CONTEXT_LOCK,
    _arb_abs_upper,
    _as_acb,
    _as_arb,
    _flint,
    _require_backend,
)


class ReplayFailure(ArithmeticError):
    """A C++ record failed an exact or directed-Arb replay check."""


def _require(condition: bool, message: str) -> None:
    if not condition:
        raise ReplayFailure(message)


def _exact_int(value: Any, name: str) -> int:
    _require(type(value) is int, f"{name} must be a JSON integer")
    return value


def _decimal_int(value: Any, name: str) -> int:
    _require(isinstance(value, str) and value, f"{name} must be a decimal string")
    if value[0] == "-":
        digits = value[1:]
    else:
        digits = value
    _require(digits.isdigit(), f"{name} is not a canonical decimal integer")
    _require(digits == "0" or not digits.startswith("0"), f"{name} has leading zeroes")
    _require(value != "-0", f"{name} uses negative zero")
    return int(value)


def _vector(record: Any, name: str, length: int) -> tuple[tuple[int, int], ...]:
    _require(isinstance(record, list) and len(record) == length, f"{name} length mismatch")
    result: list[tuple[int, int]] = []
    for index, value in enumerate(record):
        _require(isinstance(value, dict), f"{name}[{index}] must be an object")
        result.append(
            (
                _decimal_int(value.get("real_scaled"), f"{name}[{index}].real_scaled"),
                _decimal_int(value.get("imag_scaled"), f"{name}[{index}].imag_scaled"),
            )
        )
    return tuple(result)


def _centered_numerator(index: int, s: int, t: int) -> int:
    """Numerator of beta, using [x]=floor(x+1/2), including exact ties."""

    remainder = (t * index) % s
    complement = s - remainder
    return -(complement) if remainder >= complement else remainder


def _coefficient_argument(
    *, s: int, t: int, alpha: int, row: int, displacement: int
) -> Fraction:
    column = (row + displacement) % s
    first = t * displacement + _centered_numerator(row, s, t)
    second = _centered_numerator(column, s, t)
    numerator = alpha * alpha * (first * first - second * second)
    _require(numerator > 0, "normalized Gaussian exponent is not positive")
    return Fraction(numerator, s * s)


def _coefficient_ball(
    *, s: int, t: int, alpha: int, row: int, displacement: int
) -> Any:
    argument = _coefficient_argument(
        s=s, t=t, alpha=alpha, row=row, displacement=displacement
    )
    return (-arb.pi() * _as_arb(argument)).exp()


def _sharp_tail_ball(*, s: int, t: int, alpha: int, width: int) -> Any:
    """The full two-sided tail majorant used by the C++ certificate."""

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
    _require(first_argument > 0 and ratio_argument > 0, "tail exponent is not positive")
    first = (-arb.pi() * _as_arb(first_argument)).exp()
    ratio = (-arb.pi() * _as_arb(ratio_argument)).exp()
    denominator = 1 - ratio
    _require(
        denominator.is_finite() and denominator.lower() > 0,
        "Arb could not certify positivity of the tail denominator",
    )
    return 2 * first / denominator


def _deterministic_rhs(precision: int, seed: int, length: int) -> tuple[tuple[int, int], ...]:
    mask = (1 << 64) - 1
    scale = 1 << (precision - 8)
    values: list[tuple[int, int]] = []
    for _ in range(length):
        seed = (seed * 6364136223846793005 + 1442695040888963407) & mask
        real = ((seed >> 32) % 17) - 8
        seed = (seed * 6364136223846793005 + 1442695040888963407) & mask
        imaginary = ((seed >> 32) % 17) - 8
        values.append((real * scale, imaginary * scale))
    return tuple(values)


def _ceil_div(numerator: int, denominator: int) -> int:
    _require(numerator >= 0 and denominator > 0, "invalid certificate division")
    return (numerator + denominator - 1) // denominator


def _replay_integer_certificate(
    *,
    case: dict[str, Any],
    rhs: tuple[tuple[int, int], ...],
    candidate: tuple[tuple[int, int], ...],
    coefficients: tuple[tuple[int, int, int, int], ...],
) -> dict[str, int]:
    s = _exact_int(case.get("source"), "source")
    precision = _exact_int(case.get("precision"), "precision")
    width = _exact_int(case.get("band_width"), "band_width")
    one = 1 << precision
    certificate = case.get("certificate")
    _require(isinstance(certificate, dict), "certificate must be an object")

    by_row: list[list[tuple[int, int]]] = [[] for _ in range(s)]
    for row, _displacement, column, scaled in coefficients:
        by_row[row].append((column, scaled))
    retained_row_sum = max(
        (sum(abs(scaled) for _column, scaled in row) for row in by_row),
        default=0,
    )
    retained_error = 4 * width
    omitted_tail = _decimal_int(
        certificate.get("omitted_tail_units"), "certificate.omitted_tail_units"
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
    }
    for field, value in expected.items():
        reported = _decimal_int(certificate.get(field), f"certificate.{field}")
        _require(reported == value, f"{field}: C++ reported {reported}, replay found {value}")

    budget = _decimal_int(
        certificate.get("radius_budget_units"), "certificate.radius_budget_units"
    )
    _require(certificate.get("method") == "banded_woodbury_lu", "unexpected candidate method")
    _require(
        certificate.get("coefficient_table_basis_replay") is True,
        "C++ emitter did not complete exact basis probes of its private coefficient table",
    )
    _require(certificate.get("accepted") is True, "C++ case was not accepted")
    _require(certificate.get("q_below_one") is (q_upper < one), "q<1 flag mismatch")
    _require(certificate.get("q_below_half") is (2 * q_upper < one), "q<1/2 flag mismatch")
    _require(solution_error <= budget, "accepted C++ case exceeds its radius budget")
    return expected | {"radius_budget_units": budget}


def _validate_case(case: Any, *, work_precision: int, dense_width: int) -> dict[str, Any]:
    _require(isinstance(case, dict), "case must be an object")
    name = case.get("name")
    _require(isinstance(name, str) and name, "case.name must be a nonempty string")
    s = _exact_int(case.get("source"), f"{name}.source")
    t = _exact_int(case.get("target"), f"{name}.target")
    alpha = _exact_int(case.get("alpha"), f"{name}.alpha")
    precision = _exact_int(case.get("precision"), f"{name}.precision")
    width = _exact_int(case.get("band_width"), f"{name}.band_width")
    seed = _decimal_int(case.get("seed"), f"{name}.seed")
    _require(s >= 2 and t > s and alpha >= 2 and precision > 100, f"{name}: bad domain")
    _require(0 <= width and 2 * width < s, f"{name}: colliding circular band")
    _require(dense_width > width, f"{name}: dense_width must exceed the retained width")

    rhs = _vector(case.get("rhs"), f"{name}.rhs", s)
    candidate = _vector(case.get("candidate"), f"{name}.candidate", s)
    _require(rhs == _deterministic_rhs(precision, seed, s), f"{name}: RHS seed replay mismatch")
    one = 1 << precision
    _require(
        all(real * real + imaginary * imaginary <= one * one for real, imaginary in rhs),
        f"{name}: RHS leaves the closed unit disk",
    )

    coefficient_record = case.get("retained_coefficients")
    _require(isinstance(coefficient_record, list), f"{name}: coefficients must be a list")
    coefficients: list[tuple[int, int, int, int]] = []
    seen: set[tuple[int, int]] = set()
    for index, value in enumerate(coefficient_record):
        _require(isinstance(value, dict), f"{name}.coefficients[{index}] must be an object")
        row = _exact_int(value.get("row"), f"{name}.coefficients[{index}].row")
        displacement = _exact_int(
            value.get("displacement"), f"{name}.coefficients[{index}].displacement"
        )
        column = _exact_int(value.get("column"), f"{name}.coefficients[{index}].column")
        scaled = _decimal_int(value.get("scaled"), f"{name}.coefficients[{index}].scaled")
        _require(0 <= row < s, f"{name}: coefficient row outside range")
        _require(displacement != 0 and abs(displacement) <= width, f"{name}: bad displacement")
        _require(column == (row + displacement) % s, f"{name}: coefficient column mismatch")
        _require((row, displacement) not in seen, f"{name}: duplicate coefficient")
        _require(scaled >= 0, f"{name}: negative Gaussian coefficient")
        seen.add((row, displacement))
        coefficients.append((row, displacement, column, scaled))
    expected_coordinates = {
        (row, displacement)
        for row in range(s)
        for displacement in range(-width, width + 1)
        if displacement != 0
    }
    _require(seen == expected_coordinates, f"{name}: incomplete retained coefficient table")

    if s % 2 == 0:
        # This is the exact half-integer point that distinguishes ties-up from
        # ties-down for the s=8,t=9 replay case.
        _require(
            _centered_numerator(s // 2, s, t) == -(s // 2),
            f"{name}: even-s nearest-integer convention is not ties-up",
        )

    exact = _replay_integer_certificate(
        case=case,
        rhs=rhs,
        candidate=candidate,
        coefficients=tuple(coefficients),
    )
    q_upper = Fraction(exact["q_upper_units"], one)
    tail_upper = Fraction(exact["omitted_tail_units"], one)
    solution_error = Fraction(exact["solution_error_units"], one)

    coefficient_by_coordinate = {
        (row, displacement): scaled
        for row, displacement, _column, scaled in coefficients
    }
    true_coefficients: dict[tuple[int, int], Any] = {}
    for row, displacement in sorted(expected_coordinates):
        coefficient = _coefficient_ball(
            s=s,
            t=t,
            alpha=alpha,
            row=row,
            displacement=displacement,
        )
        true_coefficients[(row, displacement)] = coefficient
        approximation = _as_arb(
            Fraction(coefficient_by_coordinate[(row, displacement)], one)
        )
        error_upper = _arb_abs_upper(coefficient - approximation)
        _require(
            error_upper < Fraction(2, one),
            f"{name}: coefficient ({row},{displacement}) is not within 2 ULP",
        )

    reported_tail_ball = _sharp_tail_ball(
        s=s, t=t, alpha=alpha, width=width
    )
    _require(
        _arb_abs_upper(reported_tail_ball) <= tail_upper,
        f"{name}: omitted-tail integer does not enclose the analytic tail formula",
    )

    far_tail_ball = _sharp_tail_ball(
        s=s, t=t, alpha=alpha, width=dense_width
    )
    far_tail_upper = _arb_abs_upper(far_tail_ball)
    full_rows: list[list[Any]] = [
        [arb(int(row == column)) for column in range(s)] for row in range(s)
    ]
    maximum_full_row_upper = Fraction(0)
    maximum_omitted_row_upper = Fraction(0)
    for row in range(s):
        full_row_sum = arb(0)
        omitted_row_sum = arb(0)
        for displacement in range(-dense_width, dense_width + 1):
            if displacement == 0:
                continue
            coefficient = _coefficient_ball(
                s=s,
                t=t,
                alpha=alpha,
                row=row,
                displacement=displacement,
            )
            full_row_sum += coefficient
            if abs(displacement) > width:
                omitted_row_sum += coefficient
            full_rows[row][(row + displacement) % s] += coefficient
        full_row_upper = _arb_abs_upper(full_row_sum) + far_tail_upper
        omitted_row_upper = _arb_abs_upper(omitted_row_sum) + far_tail_upper
        maximum_full_row_upper = max(maximum_full_row_upper, full_row_upper)
        maximum_omitted_row_upper = max(maximum_omitted_row_upper, omitted_row_upper)
        # The aggregate far tail can land in any residue class.  Giving every
        # entry the full symmetric uncertainty over-encloses the true matrix,
        # but keeps the dense solve independent of any tail-allocation rule.
        uncertainty = arb(0, _as_arb(far_tail_upper))
        for column in range(s):
            full_rows[row][column] += uncertainty

    _require(
        maximum_omitted_row_upper <= tail_upper,
        f"{name}: explicitly reconstructed omitted rows exceed the C++ tail bound",
    )
    _require(
        maximum_full_row_upper <= q_upper,
        f"{name}: reconstructed full operator exceeds the C++ q bound",
    )

    matrix = acb_mat([[acb(value) for value in row] for row in full_rows])
    rhs_column = acb_mat(
        [[_as_acb((Fraction(real, one), Fraction(imaginary, one)))]
         for real, imaginary in rhs]
    )
    try:
        dense_solution = matrix.solve(rhs_column)
    except ZeroDivisionError as exc:
        raise ReplayFailure(f"{name}: Arb could not certify dense invertibility") from exc
    dense_residual = matrix * dense_solution - rhs_column
    _require(
        all(dense_residual[index, 0].contains(0) for index in range(s)),
        f"{name}: dense solve residual does not contain zero",
    )
    for index, (real, imaginary) in enumerate(candidate):
        error = _as_arb(solution_error)
        box = acb(
            _as_arb(Fraction(real, one)) + arb(0, error),
            _as_arb(Fraction(imaginary, one)) + arb(0, error),
        )
        _require(
            box.contains(dense_solution[index, 0]),
            f"{name}: dense full-operator solution leaves C++ error box at {index}",
        )

    return {
        "name": name,
        "s": s,
        "band_width": width,
        "coefficient_checks": len(coefficients),
        "solution_coordinates": s,
        "even_tie_case": s % 2 == 0,
        "solution_error_units": exact["solution_error_units"],
    }


def validate_record(
    record: Any, *, work_precision: int = 384, dense_width: int = 14
) -> dict[str, Any]:
    """Validate one complete emitter record and return a compact summary."""

    _require_backend()
    _require(isinstance(record, dict), "top-level replay record must be an object")
    _require(record.get("schema") == "pnm.normalized-inverse-replay", "wrong schema")
    _require(record.get("schema_version") == 1, "unsupported schema version")
    _require(record.get("norm") == "complex-coordinate-l1", "unexpected norm")
    cases = record.get("cases")
    _require(isinstance(cases, list) and len(cases) == 4, "expected four replay cases")
    _require(work_precision >= 256, "work_precision must be at least 256 bits")

    with _CONTEXT_LOCK:
        old_threads = ctx.threads
        try:
            ctx.threads = 1
            with ctx.workprec(work_precision):
                summaries = [
                    _validate_case(
                        case, work_precision=work_precision, dense_width=dense_width
                    )
                    for case in cases
                ]
        finally:
            ctx.threads = old_threads

    names = {summary["name"] for summary in summaries}
    _require(
        names == {"s5_w1", "s7_w2", "s8_w3_ties_up", "s5_w0"},
        "required replay cases are missing or renamed",
    )
    return {
        "schema_version": 1,
        "status": "COMPUTATIONALLY VERIFIED",
        "scope": "four finite normalized-inverse C++/Arb replay cases only",
        "backend": "python-flint/Arb",
        "backend_version": _flint.__version__,
        "flint_version": _flint.__FLINT_VERSION__,
        "work_precision": work_precision,
        "dense_half_width": dense_width,
        "cases": summaries,
    }


def _load_from_program(binary: str, runner: str | None) -> Any:
    command = [binary] if runner is None else [runner, binary]
    completed = subprocess.run(
        command,
        check=False,
        capture_output=True,
        text=True,
        timeout=120,
    )
    if completed.returncode != 0:
        raise ReplayFailure(
            f"replay emitter exited {completed.returncode}: {completed.stderr.strip()}"
        )
    _require(not completed.stderr.strip(), "replay emitter wrote unexpected stderr")
    try:
        return json.loads(completed.stdout)
    except json.JSONDecodeError as exc:
        raise ReplayFailure("replay emitter did not produce one valid JSON document") from exc


def main(argv: Sequence[str] | None = None) -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--binary", required=True, help="path passed to the replay emitter")
    parser.add_argument(
        "--runner",
        help="optional launcher such as wsl.exe; the binary is its single argument",
    )
    parser.add_argument("--work-precision", type=int, default=384)
    parser.add_argument("--dense-width", type=int, default=14)
    arguments = parser.parse_args(argv)
    record = _load_from_program(arguments.binary, arguments.runner)
    summary = validate_record(
        record,
        work_precision=arguments.work_precision,
        dense_width=arguments.dense_width,
    )
    print(json.dumps(summary, indent=2, sort_keys=True))


if __name__ == "__main__":
    main()
