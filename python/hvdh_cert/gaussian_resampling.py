"""A rigorous, reduced-parameter Harvey--van der Hoeven resampling demo.

This module implements the one-dimensional commutative square in Theorem 4.2
of Harvey--van der Hoeven, *Integer multiplication in time O(n log n)*.  It
also applies the row selector ``C`` from Section 4.2 and solves the resulting
small dense interval system to reconstruct ``F_s u`` from ``F_t(Su)``.

This is deliberately not the paper's fast map construction and is not an
integer multiplier.  Both DFTs and the interval solve are dense.  The useful
content is narrower: every infinite periodic Gaussian is enclosed using an
explicit tail majorant, and FLINT/Arb supplies directed rounding for the
transcendental and linear-algebra operations.
"""

from __future__ import annotations

from dataclasses import dataclass
from fractions import Fraction
import json
from math import gcd
import threading
from typing import Any, Sequence


PINNED_PYTHON_FLINT_VERSION = "0.9.0"
PINNED_FLINT_VERSION = "3.6.0"

try:
    import flint as _flint
    from flint import acb, acb_mat, arb, ctx, fmpq
except ImportError:  # Keep ordinary exact-only test discovery importable.
    _flint = None
    acb = acb_mat = arb = ctx = fmpq = None


class BackendUnavailable(RuntimeError):
    """The pinned python-flint/FLINT backend is unavailable."""


class BackendVersionError(RuntimeError):
    """The available python-flint/FLINT backend is not the audited release."""


class ParameterScopeError(ValueError):
    """Parameters are outside this reduced component's proved scope."""


class CertificationFailure(ArithmeticError):
    """A rigorous postcondition expected from the resampling run failed."""


class RadiusBudgetNotMet(CertificationFailure):
    """The enclosure is rigorous but wider than the requested output budget."""

    def __init__(self, certificate: "ResamplingCertificate") -> None:
        self.certificate = certificate
        super().__init__(
            "rigorous enclosure exceeds the requested radius budget: "
            f"{certificate.max_candidate_radius_upper} > "
            f"{certificate.radius_budget}"
        )


ExactReal = int | Fraction
ExactComplex = ExactReal | tuple[ExactReal, ExactReal]

_CONTEXT_LOCK = threading.RLock()


def _require_backend() -> None:
    if _flint is None:
        raise BackendUnavailable(
            "python-flint is required; use the repository's pinned "
            "output/deps/python-flint-0.9.0-venv runtime"
        )
    if _flint.__version__ != PINNED_PYTHON_FLINT_VERSION:
        raise BackendVersionError(
            f"expected python-flint {PINNED_PYTHON_FLINT_VERSION}, "
            f"found {_flint.__version__}"
        )
    if _flint.__FLINT_VERSION__ != PINNED_FLINT_VERSION:
        raise BackendVersionError(
            f"expected FLINT {PINNED_FLINT_VERSION}, "
            f"found {_flint.__FLINT_VERSION__}"
        )


def _fraction(value: ExactReal, name: str) -> Fraction:
    if isinstance(value, bool) or not isinstance(value, (int, Fraction)):
        raise TypeError(f"{name} must be an int or Fraction, not {type(value).__name__}")
    return Fraction(value)


def _normalise_input(values: Sequence[ExactComplex]) -> tuple[tuple[Fraction, Fraction], ...]:
    result: list[tuple[Fraction, Fraction]] = []
    for index, value in enumerate(values):
        if isinstance(value, tuple):
            if len(value) != 2:
                raise TypeError(f"input[{index}] complex pair must have length two")
            real = _fraction(value[0], f"input[{index}].real")
            imag = _fraction(value[1], f"input[{index}].imag")
        else:
            real = _fraction(value, f"input[{index}]")
            imag = Fraction(0)
        result.append((real, imag))
    return tuple(result)


def _as_arb(value: Fraction | int) -> Any:
    rational = Fraction(value)
    return arb(fmpq(rational.numerator, rational.denominator))


def _as_acb(value: tuple[Fraction, Fraction]) -> Any:
    return acb(_as_arb(value[0]), _as_arb(value[1]))


def _dyadic_fraction(value: Any) -> Fraction:
    """Convert an exact finite Arb midpoint or radius to a Fraction."""

    mantissa, exponent = value.man_exp()
    mantissa = int(mantissa)
    exponent = int(exponent)
    if exponent >= 0:
        return Fraction(mantissa << exponent)
    return Fraction(mantissa, 1 << (-exponent))


def _arb_abs_upper(value: Any) -> Fraction:
    return abs(_dyadic_fraction(value.mid())) + _dyadic_fraction(value.rad())


def _acb_radius_upper(value: Any) -> Fraction:
    return _dyadic_fraction(value.rad())


def _dyadic_dict(value: Fraction) -> dict[str, int | str]:
    """Serialize an exact dyadic without printing an enormous denominator."""

    denominator = value.denominator
    if denominator & (denominator - 1):  # pragma: no cover - Arb values are dyadic.
        raise CertificationFailure("an Arb bound was unexpectedly non-dyadic")
    return {
        "mantissa": str(value.numerator),
        "exponent": -(denominator.bit_length() - 1),
    }


def _nearest_integer(value: Fraction) -> int:
    """Return floor(value + 1/2), the paper's nearest-integer convention."""

    return (2 * value.numerator + value.denominator) // (2 * value.denominator)


def _validate_parameters(
    input_length: int,
    s: int,
    t: int,
    alpha: Fraction,
    half_width: int,
    precision_bits: int,
    radius_budget: Fraction,
) -> None:
    if type(s) is not int or s < 2:
        raise ParameterScopeError("s must be an integer at least 2")
    if type(t) is not int or t <= s:
        raise ParameterScopeError("t must be an integer greater than s")
    if input_length != s:
        raise ParameterScopeError(f"input length {input_length} does not equal s={s}")
    if gcd(s, t) != 1:
        raise ParameterScopeError("gcd(s, t) must be 1 so P_s is invertible")
    if alpha <= 0:
        raise ParameterScopeError("alpha must be positive")
    if type(half_width) is not int or half_width < 0:
        raise ParameterScopeError("half_width must be a nonnegative integer")
    if type(precision_bits) is not int or precision_bits < 64:
        raise ParameterScopeError("precision_bits must be an integer at least 64")
    if radius_budget <= 0:
        raise ParameterScopeError("radius_budget must be positive")

    theta = Fraction(t - s, s)
    if alpha * alpha * theta <= 1:
        raise ParameterScopeError(
            "the dense reconstruction is restricted to alpha^2*(t/s-1) > 1, "
            "the sufficient left-invertibility regime of Lemma 4.6"
        )


@dataclass(frozen=True)
class _GaussianMatrix:
    rows: tuple[tuple[Any, ...], ...]
    max_tail_upper: Fraction


def _periodic_gaussian_entry(
    *,
    s: int,
    t: int,
    k: int,
    residue: int,
    alpha: Fraction,
    half_width: int,
    kind: str,
) -> tuple[Any, Fraction]:
    """Enclose one S or T entry, including the omitted infinite tail.

    Put ``x = sk/t`` and write the summation index as ``j = r + qs``.
    If ``q0`` is nearest to ``(x-r)/s``, then every omitted term is at
    distance at least ``y0 + ns``, where ``y0=s(Q+1/2)`` and ``n>=0``.
    Consecutive majorant terms have ratio at most

        rho = exp(-pi*c*(2*s*y0+s^2)).

    Hence both omitted tails total at most

        2*exp(-pi*c*y0^2)/(1-rho).

    The appropriate ``c`` and prefactor are read directly from the definitions
    of S and T in Section 4.1.
    """

    x = Fraction(s * k, t)
    q0 = _nearest_integer((x - residue) / s)
    if kind == "S":
        coefficient = Fraction(1, 1) / (alpha * alpha)
        prefactor = Fraction(1, 1) / alpha
    elif kind == "T":
        coefficient = alpha * alpha * Fraction(t * t, s * s)
        prefactor = Fraction(1)
    else:  # pragma: no cover - private call sites are fixed.
        raise ValueError(f"unknown Gaussian matrix kind {kind!r}")

    finite_sum = arb(0)
    pi_value = arb.pi()
    for q in range(q0 - half_width, q0 + half_width + 1):
        distance = Fraction(residue + q * s) - x
        exponent = -pi_value * _as_arb(coefficient * distance * distance)
        finite_sum += exponent.exp()

    y0 = Fraction(s * (2 * half_width + 1), 2)
    first = (-pi_value * _as_arb(coefficient * y0 * y0)).exp()
    ratio_exponent = coefficient * (2 * s * y0 + s * s)
    rho = (-pi_value * _as_arb(ratio_exponent)).exp()
    denominator = 1 - rho
    if not denominator.is_finite() or not (denominator.lower() > 0):
        raise CertificationFailure("could not certify positivity of 1-rho")
    tail = _as_arb(2) * first / denominator
    scaled_tail = _as_arb(prefactor) * tail

    # A symmetric error interval is slightly wider than the true nonnegative
    # tail but avoids assuming a directed interval constructor at this layer.
    enclosed = _as_arb(prefactor) * finite_sum + arb(0, scaled_tail)
    return enclosed, _arb_abs_upper(scaled_tail)


def _gaussian_matrix(
    *,
    s: int,
    t: int,
    alpha: Fraction,
    half_width: int,
    kind: str,
) -> _GaussianMatrix:
    rows: list[tuple[Any, ...]] = []
    max_tail = Fraction(0)
    for k in range(t):
        row: list[Any] = []
        for residue in range(s):
            value, tail = _periodic_gaussian_entry(
                s=s,
                t=t,
                k=k,
                residue=residue,
                alpha=alpha,
                half_width=half_width,
                kind=kind,
            )
            row.append(value)
            max_tail = max(max_tail, tail)
        rows.append(tuple(row))
    return _GaussianMatrix(tuple(rows), max_tail)


def _matrix_vector(rows: Sequence[Sequence[Any]], vector: Sequence[Any]) -> tuple[Any, ...]:
    output: list[Any] = []
    for row in rows:
        total = acb(0)
        for coefficient, value in zip(row, vector, strict=True):
            total += coefficient * value
        output.append(total)
    return tuple(output)


def _direct_dft_balls(vector: Sequence[Any]) -> tuple[Any, ...]:
    """Normalized direct DFT: F_n(u)_k = n^-1 sum_j exp(-2pi*i*k*j/n)u_j."""

    n = len(vector)
    output: list[Any] = []
    for k in range(n):
        total = acb(0)
        for j, value in enumerate(vector):
            root = acb(fmpq(-2 * k * j, n)).exp_pi_i()
            total += root * value
        output.append(total / n)
    return tuple(output)


def direct_dft(
    values: Sequence[ExactComplex],
    *,
    precision_bits: int = 160,
) -> tuple[Any, ...]:
    """Return a rigorous dense-DFT oracle for exact rational-complex input."""

    _require_backend()
    if type(precision_bits) is not int or precision_bits < 64:
        raise ParameterScopeError("precision_bits must be an integer at least 64")
    exact_values = _normalise_input(values)
    if not exact_values:
        raise ParameterScopeError("the DFT input must be nonempty")
    with _CONTEXT_LOCK:
        old_threads = ctx.threads
        try:
            ctx.threads = 1
            with ctx.workprec(precision_bits):
                return _direct_dft_balls(tuple(_as_acb(value) for value in exact_values))
        finally:
            ctx.threads = old_threads


def _permute_ps(vector: Sequence[Any], s: int, t: int) -> tuple[Any, ...]:
    return tuple(vector[(t * j) % s] for j in range(s))


def _unpermute_ps(vector: Sequence[Any], s: int, t: int) -> tuple[Any, ...]:
    t_inverse = pow(t, -1, s)
    return tuple(vector[(t_inverse * r) % s] for r in range(s))


def _permute_pt(vector: Sequence[Any], s: int, t: int) -> tuple[Any, ...]:
    return tuple(vector[(-s * k) % t] for k in range(t))


def _selected_rows(s: int, t: int) -> tuple[int, ...]:
    return tuple(_nearest_integer(Fraction(t * ell, s)) for ell in range(s))


@dataclass(frozen=True)
class ResamplingCertificate:
    """One finite Arb certificate for the reduced resampling computation."""

    s: int
    t: int
    alpha: Fraction
    half_width: int
    precision_bits: int
    radius_budget: Fraction
    selected_rows: tuple[int, ...]
    input_values: tuple[tuple[Fraction, Fraction], ...]
    candidate: tuple[Any, ...]
    direct_oracle: tuple[Any, ...]
    commutator_residual: tuple[Any, ...]
    selected_system_residual: tuple[Any, ...]
    max_gaussian_tail_upper: Fraction
    max_candidate_radius_upper: Fraction
    backend_version: str
    flint_version: str

    def core_checks_hold(self) -> bool:
        finite = all(
            value.is_finite()
            for family in (
                self.candidate,
                self.direct_oracle,
                self.commutator_residual,
                self.selected_system_residual,
            )
            for value in family
        )
        return (
            finite
            and all(value.contains(0) for value in self.commutator_residual)
            and all(value.contains(0) for value in self.selected_system_residual)
            and all(
                candidate.contains(oracle)
                for candidate, oracle in zip(
                    self.candidate, self.direct_oracle, strict=True
                )
            )
        )

    def radius_budget_is_met(self) -> bool:
        return self.max_candidate_radius_upper <= self.radius_budget

    def certificate_is_valid(self) -> bool:
        return self.core_checks_hold() and self.radius_budget_is_met()

    @property
    def status(self) -> str:
        return "COMPUTATIONALLY VERIFIED" if self.certificate_is_valid() else "FAILED"

    def summary_dict(self) -> dict[str, Any]:
        return {
            "schema_version": 1,
            "status": self.status,
            "scope": "one-dimensional Gaussian-resampling/DFT component only",
            "s": self.s,
            "t": self.t,
            "alpha": str(self.alpha),
            "half_width": self.half_width,
            "precision_bits": self.precision_bits,
            "radius_budget": str(self.radius_budget),
            "selected_rows": list(self.selected_rows),
            "max_gaussian_tail_upper_dyadic": _dyadic_dict(
                self.max_gaussian_tail_upper
            ),
            "max_candidate_radius_upper_dyadic": _dyadic_dict(
                self.max_candidate_radius_upper
            ),
            "core_checks_hold": self.core_checks_hold(),
            "radius_budget_is_met": self.radius_budget_is_met(),
            "backend": "python-flint/Arb",
            "backend_version": self.backend_version,
            "flint_version": self.flint_version,
            "candidate_balls": [value.str(40) for value in self.candidate],
            "oracle_balls": [value.str(40) for value in self.direct_oracle],
        }

    def to_json(self) -> str:
        return json.dumps(self.summary_dict(), sort_keys=True, indent=2)


def compute_resampled_dft(
    values: Sequence[ExactComplex],
    *,
    t: int,
    alpha: ExactReal = 2,
    half_width: int = 4,
    precision_bits: int = 160,
    radius_budget: ExactReal = Fraction(1, 1 << 80),
) -> ResamplingCertificate:
    """Compute the toy resampling reconstruction and all rigorous checks.

    The input length is ``s``.  This routine returns even when the requested
    radius budget is missed, provided the rigorous solve and identity checks
    succeed.  Use :func:`certify_resampled_dft` for a strict budget contract.
    """

    _require_backend()
    exact_values = _normalise_input(values)
    s = len(exact_values)
    exact_alpha = _fraction(alpha, "alpha")
    exact_budget = _fraction(radius_budget, "radius_budget")
    _validate_parameters(
        s,
        s,
        t,
        exact_alpha,
        half_width,
        precision_bits,
        exact_budget,
    )

    with _CONTEXT_LOCK:
        old_threads = ctx.threads
        try:
            ctx.threads = 1
            with ctx.workprec(precision_bits):
                vector = tuple(_as_acb(value) for value in exact_values)
                oracle = _direct_dft_balls(vector)
                s_matrix = _gaussian_matrix(
                    s=s,
                    t=t,
                    alpha=exact_alpha,
                    half_width=half_width,
                    kind="S",
                )
                t_matrix = _gaussian_matrix(
                    s=s,
                    t=t,
                    alpha=exact_alpha,
                    half_width=half_width,
                    kind="T",
                )

                sampled = _matrix_vector(s_matrix.rows, vector)
                right = _permute_pt(_direct_dft_balls(sampled), s, t)
                left = _matrix_vector(t_matrix.rows, _permute_ps(oracle, s, t))
                commutator = tuple(
                    left_value - right_value
                    for left_value, right_value in zip(left, right, strict=True)
                )

                selected = _selected_rows(s, t)
                square_rows = tuple(t_matrix.rows[index] for index in selected)
                square = acb_mat([[acb(value) for value in row] for row in square_rows])
                right_column = acb_mat([[right[index]] for index in selected])
                try:
                    permuted_solution = square.solve(right_column)
                except ZeroDivisionError as exc:
                    raise CertificationFailure(
                        "Arb could not certify invertibility of the selected T submatrix"
                    ) from exc

                selected_residual_matrix = square * permuted_solution - right_column
                selected_residual = tuple(
                    selected_residual_matrix[index, 0] for index in range(s)
                )
                permuted_vector = tuple(permuted_solution[index, 0] for index in range(s))
                candidate = _unpermute_ps(permuted_vector, s, t)
                max_radius = max(_acb_radius_upper(value) for value in candidate)
                max_tail = max(
                    s_matrix.max_tail_upper,
                    t_matrix.max_tail_upper,
                )

                certificate = ResamplingCertificate(
                    s=s,
                    t=t,
                    alpha=exact_alpha,
                    half_width=half_width,
                    precision_bits=precision_bits,
                    radius_budget=exact_budget,
                    selected_rows=selected,
                    input_values=exact_values,
                    candidate=candidate,
                    direct_oracle=oracle,
                    commutator_residual=commutator,
                    selected_system_residual=selected_residual,
                    max_gaussian_tail_upper=max_tail,
                    max_candidate_radius_upper=max_radius,
                    backend_version=_flint.__version__,
                    flint_version=_flint.__FLINT_VERSION__,
                )
        finally:
            ctx.threads = old_threads

    if not certificate.core_checks_hold():
        raise CertificationFailure(
            "an Arb enclosure failed the commutator, solve-residual, or oracle-containment check"
        )
    return certificate


def certify_resampled_dft(
    values: Sequence[ExactComplex],
    *,
    t: int,
    alpha: ExactReal = 2,
    half_width: int = 4,
    precision_bits: int = 160,
    radius_budget: ExactReal = Fraction(1, 1 << 80),
) -> ResamplingCertificate:
    """Return a valid certificate or raise if its exact radius budget is missed."""

    certificate = compute_resampled_dft(
        values,
        t=t,
        alpha=alpha,
        half_width=half_width,
        precision_bits=precision_bits,
        radius_budget=radius_budget,
    )
    if not certificate.radius_budget_is_met():
        raise RadiusBudgetNotMet(certificate)
    return certificate


def _demo_vector() -> tuple[tuple[Fraction, Fraction], ...]:
    return tuple(
        (Fraction(j * j + 3 * j - 2, 7), Fraction(2 * j - 1, 11))
        for j in range(10)
    )


def main() -> None:
    certificate = certify_resampled_dft(
        _demo_vector(),
        t=13,
        alpha=2,
        half_width=4,
        precision_bits=160,
        radius_budget=Fraction(1, 1 << 80),
    )
    print(certificate.to_json())


if __name__ == "__main__":
    main()
