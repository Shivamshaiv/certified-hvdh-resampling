"""Independent Arb replay of the sharpened forward Gaussian ``A = S/2`` map.

The C++ program emits exact dyadic inputs and outputs plus its integer ledger.
This module does not import either repository Gaussian implementation.  For
each target row it independently sums the full periodic Gaussian over integer
translates, encloses the two infinite tails by a directed Arb geometric bound,
and proves that the exact row lies inside the emitted strict L1 ULP radius.

This is finite cross-language evidence for four deterministic parameter axes.
It is not a source-refinement theorem or an asymptotic multiplication result.
"""

from __future__ import annotations

import argparse
from fractions import Fraction
from math import gcd, isqrt
import json
import subprocess
import threading
from typing import Any


PINNED_PYTHON_FLINT_VERSION = "0.9.0"
PINNED_FLINT_VERSION = "3.6.0"
DEFAULT_WORK_PRECISION = 640
DEFAULT_TAIL_HALF_WIDTH = 48

try:
    import flint as _flint
    from flint import arb, ctx, fmpq
except ImportError:  # Keep the exact parser importable without Arb installed.
    _flint = None
    arb = ctx = fmpq = None


class ReplayFailure(ArithmeticError):
    """A forward-A record failed an exact or directed-Arb replay check."""


_CONTEXT_LOCK = threading.RLock()

_TOP_KEYS = {
    "schema",
    "schema_version",
    "norm",
    "fixed_point_encoding",
    "ideal_operator",
    "cutoff",
    "cases",
}
_CASE_KEYS = {
    "name",
    "source",
    "target",
    "alpha",
    "precision",
    "band_width",
    "seed",
    "floor_quotients",
    "remainders",
    "q_per_target",
    "input",
    "output",
    "trace",
}
_TRACE_KEYS = {
    "parameter_certificate_holds",
    "source_tail_certificate_holds",
    "source_term_count_certificate_holds",
    "source_exponential_certificates_hold",
    "source_error_certificate_holds",
    "source_map_norm_certificate_holds",
    "source_error_implies_16p",
    "complete_tape_cost_certificate_holds",
    "all_outputs_in_unit_disk",
    "a_error_strict",
    "output_error_strict",
    "source_truncation_radius",
    "gaussian_weights",
    "complex_products",
    "exact_coordinate_additions",
    "maximum_source_retained_terms",
    "maximum_source_coefficient_error_units",
    "maximum_source_product_rounding_error_units",
    "source_tail_error_units",
    "source_map_norm_upper_units",
    "a_error_units",
    "output_error_units",
}
_COMPLEX_KEYS = {"real_scaled", "imag_scaled"}


def _require(condition: bool, message: str) -> None:
    if not condition:
        raise ReplayFailure(message)


def _require_backend() -> None:
    _require(_flint is not None, "python-flint is required for forward-A replay")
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


def _integer_vector(value: Any, name: str, length: int) -> tuple[int, ...]:
    _require(isinstance(value, list) and len(value) == length, f"{name} length mismatch")
    return tuple(_exact_int(item, f"{name}[{index}]") for index, item in enumerate(value))


def _complex_vector(
    value: Any, name: str, length: int
) -> tuple[tuple[int, int], ...]:
    _require(isinstance(value, list) and len(value) == length, f"{name} length mismatch")
    result: list[tuple[int, int]] = []
    for index, raw in enumerate(value):
        item_name = f"{name}[{index}]"
        item = _require_keys(raw, _COMPLEX_KEYS, item_name)
        result.append(
            (
                _decimal_int(item["real_scaled"], f"{item_name}.real_scaled"),
                _decimal_int(item["imag_scaled"], f"{item_name}.imag_scaled"),
            )
        )
    return tuple(result)


def _ceil_div(numerator: int, denominator: int) -> int:
    _require(numerator >= 0 and denominator > 0, "invalid ceiling division")
    return (numerator + denominator - 1) // denominator


def _ceil_sqrt(value: int) -> int:
    root = isqrt(value)
    return root if root * root == value else root + 1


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


def _row_plan(
    source: int, target: int, radius: int
) -> tuple[tuple[int, ...], tuple[int, ...], tuple[tuple[int, ...], ...]]:
    quotients: list[int] = []
    remainders: list[int] = []
    retained: list[tuple[int, ...]] = []
    cutoff = radius * target
    for row in range(target):
        quotient, remainder = divmod(source * row, target)
        offsets = tuple(
            displacement
            for displacement in range(-radius - 2, radius + 3)
            if abs(target * displacement - remainder) < cutoff
        )
        quotients.append(quotient)
        remainders.append(remainder)
        retained.append(offsets)
    return tuple(quotients), tuple(remainders), tuple(retained)


def _as_arb(value: Fraction | int) -> Any:
    rational = Fraction(value)
    return arb(fmpq(rational.numerator, rational.denominator))


def _dyadic_fraction(value: Any) -> Fraction:
    _require(value.is_exact() and value.is_finite(), "expected an exact Arb endpoint")
    mantissa, exponent = value.man_exp()
    mantissa = int(mantissa)
    exponent = int(exponent)
    return Fraction(mantissa << exponent) if exponent >= 0 else Fraction(
        mantissa, 1 << (-exponent)
    )


def _abs_upper(value: Any) -> Fraction:
    return _dyadic_fraction(value.abs_upper())


def _upper(value: Any) -> Fraction:
    return _dyadic_fraction(value.upper())


def _gaussian_weight(*, displacement: int, remainder: int, target: int, alpha: int) -> Any:
    shifted = Fraction(target * displacement - remainder, target)
    exponent = shifted * shifted / (alpha * alpha)
    return (-arb.pi() * _as_arb(exponent)).exp() / (2 * alpha)


def _two_sided_far_tail(
    *, half_width: int, remainder: int, target: int, alpha: int
) -> Any:
    """Enclose all Gaussian weights with ``|j| > half_width``.

    On both tails, consecutive absolute distances grow by one.  The quotient
    of successive exponentials is at most
    ``exp(-pi*(2*half_width+1)/alpha^2)`` because ``0 <= remainder/target < 1``.
    The first omitted term on each side is retained explicitly in the
    numerator, so this geometric majorant is outward and row-specific.
    """

    ratio_exponent = Fraction(2 * half_width + 1, alpha * alpha)
    ratio = (-arb.pi() * _as_arb(ratio_exponent)).exp()
    denominator = 1 - ratio
    _require(
        denominator.is_finite() and denominator.lower() > 0,
        "Arb could not certify positivity of the far-tail denominator",
    )
    first = _gaussian_weight(
        displacement=half_width + 1,
        remainder=remainder,
        target=target,
        alpha=alpha,
    ) + _gaussian_weight(
        displacement=-half_width - 1,
        remainder=remainder,
        target=target,
        alpha=alpha,
    )
    return first / denominator


def _replay_full_periodic_rows(
    *,
    case_name: str,
    source: int,
    target: int,
    alpha: int,
    precision: int,
    radius: int,
    half_width: int,
    quotients: tuple[int, ...],
    remainders: tuple[int, ...],
    retained: tuple[tuple[int, ...], ...],
    input_values: tuple[tuple[int, int], ...],
    output_values: tuple[tuple[int, int], ...],
    error_units: int,
    norm_units: int,
    tail_units: int,
) -> dict[str, Any]:
    _require(half_width > radius + 4, f"{case_name}: tail half-width is too small")
    one = 1 << precision
    maximum_real = max(abs(real) for real, _imaginary in input_values)
    maximum_imaginary = max(abs(imaginary) for _real, imaginary in input_values)
    maximum_l1_error = Fraction(0)
    maximum_row_sum = Fraction(0)
    maximum_omitted_sum = Fraction(0)

    for row in range(target):
        finite_real = arb(0)
        finite_imaginary = arb(0)
        finite_row_sum = arb(0)
        omitted_inside_window = arb(0)
        retained_set = set(retained[row])
        for displacement in range(-half_width, half_width + 1):
            weight = _gaussian_weight(
                displacement=displacement,
                remainder=remainders[row],
                target=target,
                alpha=alpha,
            )
            input_index = (quotients[row] + displacement) % source
            real, imaginary = input_values[input_index]
            finite_real += weight * _as_arb(Fraction(real, one))
            finite_imaginary += weight * _as_arb(Fraction(imaginary, one))
            finite_row_sum += weight
            if displacement not in retained_set:
                omitted_inside_window += weight

        far_tail = _two_sided_far_tail(
            half_width=half_width,
            remainder=remainders[row],
            target=target,
            alpha=alpha,
        )
        real_tail_radius = far_tail * _as_arb(Fraction(maximum_real, one))
        imaginary_tail_radius = far_tail * _as_arb(
            Fraction(maximum_imaginary, one)
        )
        exact_real_enclosure = finite_real + arb(0, real_tail_radius)
        exact_imaginary_enclosure = finite_imaginary + arb(
            0, imaginary_tail_radius
        )
        emitted_real, emitted_imaginary = output_values[row]
        emitted_real_ball = _as_arb(Fraction(emitted_real, one))
        emitted_imaginary_ball = _as_arb(Fraction(emitted_imaginary, one))
        l1_upper = _abs_upper(exact_real_enclosure - emitted_real_ball) + _abs_upper(
            exact_imaginary_enclosure - emitted_imaginary_ball
        )
        maximum_l1_error = max(maximum_l1_error, l1_upper)
        _require(
            l1_upper < Fraction(error_units, one),
            f"{case_name}: full periodic row {row} leaves the strict C++ L1 radius",
        )

        row_sum_upper = _upper(finite_row_sum + far_tail)
        maximum_row_sum = max(maximum_row_sum, row_sum_upper)
        _require(
            row_sum_upper < Fraction(norm_units, one),
            f"{case_name}: full periodic row {row} exceeds the emitted norm cap",
        )

        omitted_upper = _upper(omitted_inside_window + far_tail)
        maximum_omitted_sum = max(maximum_omitted_sum, omitted_upper)
        _require(
            omitted_upper < Fraction(tail_units, one),
            f"{case_name}: open-cutoff tail exceeds the emitted ULP cap",
        )

    return {
        "rows_replayed": target,
        "tail_half_width": half_width,
        "maximum_l1_error_over_ulp": {
            "numerator": str(maximum_l1_error.numerator * one),
            "denominator": str(maximum_l1_error.denominator),
        },
        "maximum_row_sum_upper": {
            "numerator": str(maximum_row_sum.numerator),
            "denominator": str(maximum_row_sum.denominator),
        },
        "maximum_omitted_sum_over_ulp": {
            "numerator": str(maximum_omitted_sum.numerator * one),
            "denominator": str(maximum_omitted_sum.denominator),
        },
    }


def _validate_case(case_value: Any, *, tail_half_width: int) -> dict[str, Any]:
    case = _require_keys(case_value, _CASE_KEYS, "case")
    name = case["name"]
    _require(isinstance(name, str) and name, "case.name must be a nonempty string")
    source = _exact_int(case["source"], f"{name}.source")
    target = _exact_int(case["target"], f"{name}.target")
    alpha = _exact_int(case["alpha"], f"{name}.alpha")
    precision = _exact_int(case["precision"], f"{name}.precision")
    band_width = _exact_int(case["band_width"], f"{name}.band_width")
    seed = _decimal_int(case["seed"], f"{name}.seed", unsigned=True)
    one = 1 << precision
    _require(
        precision > 100
        and source >= 2
        and source < target
        and alpha >= 2
        and gcd(source, target) == 1
        and 0 <= band_width <= (source - 1) // 2
        and target < one
        and alpha * alpha < precision
        and alpha * alpha * (target - source) >= source,
        f"{name}: parameters leave the residual-certified finite domain",
    )

    radius = alpha * _ceil_sqrt(precision)
    quotients, remainders, retained = _row_plan(source, target, radius)
    emitted_quotients = _integer_vector(
        case["floor_quotients"], f"{name}.floor_quotients", target
    )
    emitted_remainders = _integer_vector(
        case["remainders"], f"{name}.remainders", target
    )
    emitted_counts = _integer_vector(
        case["q_per_target"], f"{name}.q_per_target", target
    )
    expected_counts = tuple(len(offsets) for offsets in retained)
    _require(emitted_quotients == quotients, f"{name}: floor quotient plan mismatch")
    _require(emitted_remainders == remainders, f"{name}: remainder plan mismatch")
    _require(emitted_counts == expected_counts, f"{name}: open-cutoff q counts mismatch")
    boundary_rows = 0
    cutoff = radius * target
    for row, offsets in enumerate(retained):
        _require(
            all(abs(target * displacement - remainders[row]) < cutoff for displacement in offsets),
            f"{name}: retained an offset on or outside the open cutoff",
        )
        equality_offsets = tuple(
            displacement
            for displacement in range(-radius - 1, radius + 2)
            if abs(target * displacement - remainders[row]) == cutoff
        )
        if equality_offsets:
            boundary_rows += 1
            _require(
                all(displacement not in offsets for displacement in equality_offsets),
                f"{name}: an equality endpoint was retained",
            )
    _require(boundary_rows > 0, f"{name}: case does not exercise an open boundary")

    input_values = _complex_vector(case["input"], f"{name}.input", source)
    output_values = _complex_vector(case["output"], f"{name}.output", target)
    _require(
        input_values == _deterministic_input(precision, seed, source),
        f"{name}: deterministic seed replay mismatch",
    )
    _require(
        all(real * real + imaginary * imaginary <= one * one for real, imaginary in input_values),
        f"{name}: input leaves the closed unit disk",
    )
    _require(
        all(real * real + imaginary * imaginary <= one * one for real, imaginary in output_values),
        f"{name}: output leaves the closed unit disk",
    )

    trace = _require_keys(case["trace"], _TRACE_KEYS, f"{name}.trace")
    for field in {
        "parameter_certificate_holds",
        "source_tail_certificate_holds",
        "source_term_count_certificate_holds",
        "source_exponential_certificates_hold",
        "source_error_certificate_holds",
        "source_map_norm_certificate_holds",
        "source_error_implies_16p",
        "complete_tape_cost_certificate_holds",
        "all_outputs_in_unit_disk",
        "a_error_strict",
        "output_error_strict",
    }:
        _require(
            _boolean(trace[field], f"{name}.trace.{field}"),
            f"{name}: required forward certificate flag {field} is false",
        )

    maximum_q = max(expected_counts)
    total_q = sum(expected_counts)
    integer_trace_fields = {
        "source_truncation_radius": radius,
        "gaussian_weights": total_q,
        "complex_products": total_q,
        "exact_coordinate_additions": 2 * total_q,
        "maximum_source_retained_terms": maximum_q,
    }
    for field, expected in integer_trace_fields.items():
        actual = _exact_int(trace[field], f"{name}.trace.{field}")
        _require(
            actual == expected,
            f"{name}: {field} mismatch: reported {actual}, replayed {expected}",
        )

    coefficient_error = _ceil_div(maximum_q * (alpha + 1), alpha)
    product_error = 2 * maximum_q
    tail_error = 1
    combined_error = coefficient_error + product_error + tail_error
    direct_combined_error = _ceil_div(maximum_q * (3 * alpha + 1), alpha) + 1
    _require(
        combined_error == direct_combined_error,
        f"{name}: split and combined sharp ledgers disagree",
    )
    norm_upper = _ceil_div(one * (alpha + 1), 2 * alpha)
    decimal_trace_fields = {
        "maximum_source_coefficient_error_units": coefficient_error,
        "maximum_source_product_rounding_error_units": product_error,
        "source_tail_error_units": tail_error,
        "source_map_norm_upper_units": norm_upper,
        "a_error_units": combined_error,
        "output_error_units": combined_error,
    }
    for field, expected in decimal_trace_fields.items():
        actual = _decimal_int(trace[field], f"{name}.trace.{field}", unsigned=True)
        _require(
            actual == expected,
            f"{name}: {field} mismatch: reported {actual}, replayed {expected}",
        )
    _require(combined_error <= 16 * precision, f"{name}: sharp A bound misses 16p")
    _require(norm_upper <= one, f"{name}: source map norm cap exceeds one")

    arb_summary = _replay_full_periodic_rows(
        case_name=name,
        source=source,
        target=target,
        alpha=alpha,
        precision=precision,
        radius=radius,
        half_width=tail_half_width,
        quotients=quotients,
        remainders=remainders,
        retained=retained,
        input_values=input_values,
        output_values=output_values,
        error_units=combined_error,
        norm_units=norm_upper,
        tail_units=tail_error,
    )
    return {
        "name": name,
        "source": source,
        "target": target,
        "precision": precision,
        "maximum_q": maximum_q,
        "open_boundary_rows": boundary_rows,
        "coefficient_error_units": coefficient_error,
        "product_error_units": product_error,
        "tail_error_units": tail_error,
        "output_error_units": combined_error,
        "norm_upper_units": str(norm_upper),
        **arb_summary,
    }


def validate_record(
    record_value: Any,
    *,
    work_precision: int = DEFAULT_WORK_PRECISION,
    tail_half_width: int = DEFAULT_TAIL_HALF_WIDTH,
) -> dict[str, Any]:
    """Validate one emitter record and return a compact JSON-safe summary."""

    _require_backend()
    record = _require_keys(record_value, _TOP_KEYS, "top-level record")
    _require(record["schema"] == "pnm.forward-a-replay", "wrong schema")
    _require(record["schema_version"] == 1, "unsupported schema version")
    _require(record["norm"] == "complex-coordinate-l1", "unexpected norm")
    _require(
        record["fixed_point_encoding"]
        == "signed-decimal-integer-times-2^-precision",
        "unexpected fixed-point encoding",
    )
    _require(record["ideal_operator"] == "full-periodic-S-over-2", "wrong operator")
    _require(
        record["cutoff"] == "abs(target*j-remainder)<m*target",
        "wrong open-cutoff convention",
    )
    cases = record["cases"]
    _require(isinstance(cases, list) and len(cases) == 4, "expected four replay cases")
    _require(work_precision >= 512, "work precision must be at least 512 bits")
    _require(tail_half_width >= 40, "tail half-width must be at least 40")

    with _CONTEXT_LOCK:
        old_threads = ctx.threads
        try:
            ctx.threads = 1
            with ctx.workprec(work_precision):
                summaries = [
                    _validate_case(case, tail_half_width=tail_half_width)
                    for case in cases
                ]
        finally:
            ctx.threads = old_threads

    names = {summary["name"] for summary in summaries}
    _require(
        names
        == {"p104_s5_t8", "p104_s7_t16", "p256_s5_t8", "p256_s7_t16"},
        "required forward-A replay cases are missing or renamed",
    )
    _require(
        {(summary["precision"], summary["source"], summary["target"]) for summary in summaries}
        == {(104, 5, 8), (104, 7, 16), (256, 5, 8), (256, 7, 16)},
        "precision/axis coverage is incomplete",
    )
    return {
        "schema_version": 1,
        "status": "COMPUTATIONALLY VERIFIED",
        "scope": "four finite forward Gaussian A axes only",
        "backend": "python-flint/Arb directed full-periodic summation",
        "python_flint_version": _flint.__version__,
        "flint_version": _flint.__FLINT_VERSION__,
        "work_precision": work_precision,
        "tail_half_width": tail_half_width,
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
            f"forward-A emitter exited {completed.returncode}: "
            f"{completed.stderr.strip()}"
        )
    _require(not completed.stderr.strip(), "forward-A emitter wrote unexpected stderr")
    try:
        return json.loads(completed.stdout, object_pairs_hook=_unique_object)
    except json.JSONDecodeError as error:
        raise ReplayFailure(
            f"forward-A emitter did not produce one JSON document: {error}"
        ) from error


def main() -> int:
    parser = argparse.ArgumentParser(
        description="Independently replay the C++ forward Gaussian A certificate"
    )
    parser.add_argument("--binary", required=True, help="path to pnm_forward_a_replay")
    parser.add_argument(
        "--runner",
        default=None,
        help="optional runner placed before the emitter path (for example wsl)",
    )
    parser.add_argument("--work-precision", type=int, default=DEFAULT_WORK_PRECISION)
    parser.add_argument("--tail-half-width", type=int, default=DEFAULT_TAIL_HALF_WIDTH)
    arguments = parser.parse_args()
    try:
        record = load_record_from_program(arguments.binary, arguments.runner)
        summary = validate_record(
            record,
            work_precision=arguments.work_precision,
            tail_half_width=arguments.tail_half_width,
        )
    except (ReplayFailure, OSError, subprocess.SubprocessError) as error:
        print(f"forward-A replay failed: {error}")
        return 1
    print(json.dumps(summary, indent=2, sort_keys=True))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
