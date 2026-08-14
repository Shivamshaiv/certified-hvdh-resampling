"""Certified experimental solve for the normalized HvdH system ``N = I + E``.

The midpoint candidate is produced by a circular-banded Woodbury/no-pivot LU
factorization.  That factorization is deliberately untrusted.  Correctness of
the returned enclosure uses only a directed-Arb residual for ``N_w``, the
analytic tail ``delta_w >= ||E-E_w||_infinity``, and the published inverse norm
bound ``||N^-1||_infinity <= 1/(1-q)``.

This is a finite experimental component, not a uniform stability or complexity
theorem and not an end-to-end integer multiplier.
"""

from __future__ import annotations

from dataclasses import dataclass
from fractions import Fraction
import json
from math import gcd
from typing import Any, Sequence

from flint import acb, arb, ctx

from hvdh_cert.gaussian_resampling import (
    ExactComplex,
    ExactReal,
    _CONTEXT_LOCK,
    _arb_abs_upper,
    _as_acb,
    _as_arb,
    _dyadic_dict,
    _dyadic_fraction,
    _fraction,
    _nearest_integer,
    _normalise_input,
    _require_backend,
    _flint,
)


class NormalizedSolveScopeError(ValueError):
    """Parameters are outside the certified circular-band experiment."""


class CandidateSolveFailure(ArithmeticError):
    """The untrusted candidate generator failed before residual certification."""


class NormalizedCertificationFailure(ArithmeticError):
    """A rigorous normalized-solve postcondition failed."""


class NormalizedRadiusBudgetNotMet(NormalizedCertificationFailure):
    """The solve is rigorously enclosed but misses the requested error budget."""

    def __init__(self, certificate: "NormalizedSolveCertificate") -> None:
        self.certificate = certificate
        super().__init__(
            "normalized solve exceeds the requested error budget: "
            f"{certificate.solution_error_upper} > {certificate.radius_budget}"
        )


@dataclass(frozen=True)
class SolveOperationCounts:
    """Complex scalar-operation proxy for candidate generation only.

    Transcendental matrix construction, midpoint extraction, certification,
    allocation, and bit complexity are deliberately excluded.
    """

    precompute: int
    per_rhs: int
    band_matrix_nonzeros: int
    corner_rank: int

    @property
    def total(self) -> int:
        return self.precompute + self.per_rhs

    def to_dict(self) -> dict[str, int]:
        return {
            "precompute": self.precompute,
            "per_rhs": self.per_rhs,
            "total": self.total,
            "band_matrix_nonzeros": self.band_matrix_nonzeros,
            "corner_rank": self.corner_rank,
        }


@dataclass
class _OperationCounter:
    precompute: int = 0
    per_rhs: int = 0

    def bump(self, phase: str, count: int = 1) -> None:
        if phase == "precompute":
            self.precompute += count
        elif phase == "per_rhs":
            self.per_rhs += count
        else:  # pragma: no cover - private call sites are fixed.
            raise ValueError(f"unknown operation phase {phase!r}")


def _point(value: Any) -> Any:
    """Discard every radius, making an explicitly untrusted dyadic point."""

    candidate = acb(value)
    return acb(candidate.real.mid(), candidate.imag.mid())


def _acb_abs_upper(value: Any) -> Fraction:
    return _dyadic_fraction(value.abs_upper())


def _beta(index: int, s: int, t: int) -> Fraction:
    value = Fraction(t * index, s)
    return value - _nearest_integer(value)


def _validate_parameters(
    *,
    s: int,
    t: int,
    alpha: Fraction,
    band_width: int,
    precision_bits: int,
    radius_budget: Fraction,
) -> None:
    if s < 2:
        raise NormalizedSolveScopeError("the right-hand side must have length at least 2")
    if type(t) is not int or t <= s:
        raise NormalizedSolveScopeError("t must be an integer greater than s")
    if gcd(s, t) != 1:
        raise NormalizedSolveScopeError("gcd(s,t) must be 1 in this experiment")
    if alpha <= 0:
        raise NormalizedSolveScopeError("alpha must be positive")
    if type(band_width) is not int or band_width < 0:
        raise NormalizedSolveScopeError("band_width must be a nonnegative integer")
    if 2 * band_width >= s:
        raise NormalizedSolveScopeError(
            "a collision-free circular band requires 2*band_width < s"
        )
    if type(precision_bits) is not int or precision_bits < 64:
        raise NormalizedSolveScopeError("precision_bits must be an integer at least 64")
    if radius_budget <= 0:
        raise NormalizedSolveScopeError("radius_budget must be positive")
    theta = Fraction(t - s, s)
    if alpha * alpha * theta < 1:
        raise NormalizedSolveScopeError(
            "the certificate uses Lemma 4.6 and requires alpha^2*(t/s-1) >= 1"
        )


@dataclass(frozen=True)
class _NormalizedBandData:
    # Each row stores only its ``2w+1`` circular-band entries as
    # ``(column, directed_Arb_coefficient)`` pairs.  Keeping this structure
    # sparse is part of the executable claim: neither candidate generation nor
    # residual certification allocates or scans an ``s``-by-``s`` matrix.
    rows: tuple[tuple[tuple[int, Any], ...], ...]
    q_upper: Fraction
    delta_upper: Fraction


def _normalized_band_data(
    *,
    s: int,
    t: int,
    alpha: Fraction,
    band_width: int,
) -> _NormalizedBandData:
    """Build directed-Arb ``N_w`` and analytic bounds for ``q`` and ``delta_w``."""

    betas = tuple(_beta(index, s, t) for index in range(s))
    pi_value = arb.pi()
    alpha_square = alpha * alpha
    rows: list[list[tuple[int, Any]]] = [[] for _ in range(s)]
    for ell in range(s):
        rows[ell].append((ell, arb(1)))
        for displacement in range(-band_width, band_width + 1):
            if displacement == 0:
                continue
            exponent_argument = alpha_square * (
                (Fraction(t * displacement, s) + betas[ell]) ** 2
                - betas[(ell + displacement) % s] ** 2
            )
            if exponent_argument <= 0:
                raise NormalizedCertificationFailure(
                    "a supposedly decaying normalized Gaussian term was nonpositive"
                )
            coefficient = (-pi_value * _as_arb(exponent_argument)).exp()
            column = (ell + displacement) % s
            rows[ell].append((column, coefficient))

    x = alpha_square * Fraction(t - s, s)
    q_ball = _as_arb(Fraction(201, 100)) * (
        -pi_value * _as_arb(x) / 2
    ).exp()
    q_upper = _arb_abs_upper(q_ball)
    if q_upper >= Fraction(1, 2):
        raise NormalizedCertificationFailure(
            "the computed Lemma 4.6 q bound is not < 1/2"
        )

    a_value = 2 * pi_value * _as_arb(x)
    start = Fraction(2 * band_width + 1, 2)
    first = (-a_value * _as_arb(start * start)).exp()
    ratio = (-2 * a_value * _as_arb(start)).exp()
    denominator = 1 - ratio
    if not denominator.is_finite() or not (denominator.lower() > 0):
        raise NormalizedCertificationFailure(
            "could not certify positivity of the Gaussian band-tail denominator"
        )
    weak_delta_ball = 2 * first / denominator
    weak_delta_upper = _arb_abs_upper(weak_delta_ball)

    # Lemma 4.6 first proves the stronger displacement estimate
    #
    #   (t h/s + beta_l)^2 - beta_(l+h)^2
    #     > (1+theta)^2 (|h|-1/2)^2 - 1/4,
    #
    # before weakening it to a theta-only bound.  Retaining that inequality
    # gives a certified tail width O(1 + sqrt(p)/alpha), even close to the
    # relaxed endpoint alpha^2*theta = 1.
    one_plus_theta = Fraction(t, s)
    c_value = pi_value * _as_arb(alpha_square * one_plus_theta * one_plus_theta)
    sharp_first = (
        pi_value * _as_arb(alpha_square) / 4
        - c_value * _as_arb(start * start)
    ).exp()
    sharp_ratio = (-2 * c_value * _as_arb(start)).exp()
    sharp_denominator = 1 - sharp_ratio
    if not sharp_denominator.is_finite() or not (sharp_denominator.lower() > 0):
        raise NormalizedCertificationFailure(
            "could not certify positivity of the sharp Gaussian band-tail denominator"
        )
    sharp_delta_ball = 2 * sharp_first / sharp_denominator
    sharp_delta_upper = _arb_abs_upper(sharp_delta_ball)

    # Each dyadic value is independently an outward upper bound, so their
    # ordinary exact minimum remains an upper bound for the same tail norm.
    delta_upper = min(weak_delta_upper, sharp_delta_upper)
    return _NormalizedBandData(
        tuple(tuple(sorted(row, key=lambda entry: entry[0])) for row in rows),
        q_upper,
        delta_upper,
    )


def _band_lu_factor(
    matrix: Sequence[dict[int, Any]],
    width: int,
    counter: _OperationCounter,
) -> list[dict[int, Any]]:
    """Untrusted no-pivot LU for an ordinary banded midpoint matrix."""

    n = len(matrix)
    lu = [
        {column: _point(value) for column, value in row.items()}
        for row in matrix
    ]
    for pivot_index in range(n):
        pivot = lu[pivot_index].get(pivot_index, acb(0))
        if pivot.is_zero():
            raise CandidateSolveFailure("zero pivot in midpoint banded LU")
        for row in range(pivot_index + 1, min(n, pivot_index + width + 1)):
            below = lu[row].get(pivot_index, acb(0))
            if below.is_zero():
                continue
            factor = _point(below / pivot)
            counter.bump("precompute")
            lu[row][pivot_index] = factor
            for column in range(pivot_index + 1, min(n, pivot_index + width + 1)):
                pivot_entry = lu[pivot_index].get(column, acb(0))
                if pivot_entry.is_zero():
                    continue
                lu[row][column] = _point(
                    lu[row].get(column, acb(0)) - factor * pivot_entry
                )
                counter.bump("precompute", 2)
    return lu


def _band_lu_solve(
    lu: Sequence[dict[int, Any]],
    width: int,
    right_hand_side: Sequence[Any],
    counter: _OperationCounter,
    phase: str,
) -> list[Any]:
    n = len(lu)
    forward: list[Any] = []
    for row in range(n):
        value = _point(right_hand_side[row])
        for column in range(max(0, row - width), row):
            coefficient = lu[row].get(column, acb(0))
            if coefficient.is_zero():
                continue
            value = _point(value - coefficient * forward[column])
            counter.bump(phase, 2)
        forward.append(value)
    result = [acb(0) for _ in range(n)]
    for row in range(n - 1, -1, -1):
        value = forward[row]
        for column in range(row + 1, min(n, row + width + 1)):
            coefficient = lu[row].get(column, acb(0))
            if coefficient.is_zero():
                continue
            value = _point(value - coefficient * result[column])
            counter.bump(phase, 2)
        pivot = lu[row].get(row, acb(0))
        if pivot.is_zero():
            raise CandidateSolveFailure("zero pivot in midpoint banded backsolve")
        result[row] = _point(value / pivot)
        counter.bump(phase)
    return result


def _dense_lu_factor(
    matrix: Sequence[Sequence[Any]],
    counter: _OperationCounter,
) -> list[list[Any]]:
    n = len(matrix)
    lu = [[_point(value) for value in row] for row in matrix]
    for pivot_index in range(n):
        pivot = lu[pivot_index][pivot_index]
        if pivot.is_zero():
            raise CandidateSolveFailure("zero pivot in midpoint Woodbury core LU")
        for row in range(pivot_index + 1, n):
            factor = _point(lu[row][pivot_index] / pivot)
            counter.bump("precompute")
            lu[row][pivot_index] = factor
            for column in range(pivot_index + 1, n):
                lu[row][column] = _point(
                    lu[row][column] - factor * lu[pivot_index][column]
                )
                counter.bump("precompute", 2)
    return lu


def _dense_lu_solve(
    lu: Sequence[Sequence[Any]],
    right_hand_side: Sequence[Any],
    counter: _OperationCounter,
    phase: str,
) -> list[Any]:
    n = len(lu)
    forward: list[Any] = []
    for row in range(n):
        value = _point(right_hand_side[row])
        for column in range(row):
            value = _point(value - lu[row][column] * forward[column])
            counter.bump(phase, 2)
        forward.append(value)
    result = [acb(0) for _ in range(n)]
    for row in range(n - 1, -1, -1):
        value = forward[row]
        for column in range(row + 1, n):
            value = _point(value - lu[row][column] * result[column])
            counter.bump(phase, 2)
        pivot = lu[row][row]
        if pivot.is_zero():
            raise CandidateSolveFailure("zero pivot in midpoint Woodbury core backsolve")
        result[row] = _point(value / pivot)
        counter.bump(phase)
    return result


def _woodbury_candidate(
    band_rows: Sequence[Sequence[tuple[int, Any]]],
    right_hand_side: Sequence[Any],
    width: int,
) -> tuple[tuple[Any, ...], SolveOperationCounts]:
    """Generate an untrusted point using a rank-``2w`` corner correction."""

    n = len(band_rows)
    counter = _OperationCounter()
    boundary_rows = tuple(range(width)) + tuple(range(n - width, n))
    rank = len(boundary_rows)
    boundary_index = {row: index for index, row in enumerate(boundary_rows)}
    ordinary: list[dict[int, Any]] = []
    correction_rows: list[list[tuple[int, Any]]] = [[] for _ in boundary_rows]
    for row, entries in enumerate(band_rows):
        ordinary_row: dict[int, Any] = {}
        for column, coefficient_ball in entries:
            coefficient = _point(coefficient_ball)
            if abs(row - column) <= width:
                ordinary_row[column] = coefficient
            else:
                correction_index = boundary_index.get(row)
                if correction_index is None:
                    raise CandidateSolveFailure(
                        "a circular wrap entry occurred outside the boundary rows"
                    )
                correction_rows[correction_index].append((column, coefficient))
        ordinary.append(ordinary_row)

    ordinary_lu = _band_lu_factor(ordinary, width, counter)
    inverse_u_columns: list[list[Any]] = []
    for boundary_row in boundary_rows:
        basis = [acb(0) for _ in range(n)]
        basis[boundary_row] = acb(1)
        inverse_u_columns.append(
            _band_lu_solve(
                ordinary_lu,
                width,
                basis,
                counter,
                "precompute",
            )
        )

    core = [[acb(int(row == column)) for column in range(rank)] for row in range(rank)]
    for row in range(rank):
        for column in range(rank):
            value = core[row][column]
            for index, coefficient in correction_rows[row]:
                value = _point(
                    value + coefficient * inverse_u_columns[column][index]
                )
                counter.bump("precompute", 2)
            core[row][column] = value
    core_lu = _dense_lu_factor(core, counter) if rank else []

    base_solution = _band_lu_solve(
        ordinary_lu,
        width,
        right_hand_side,
        counter,
        "per_rhs",
    )
    projected: list[Any] = []
    for row in range(rank):
        value = acb(0)
        for index, coefficient in correction_rows[row]:
            value = _point(value + coefficient * base_solution[index])
            counter.bump("per_rhs", 2)
        projected.append(value)
    core_solution = (
        _dense_lu_solve(core_lu, projected, counter, "per_rhs") if rank else []
    )
    result: list[Any] = []
    for row in range(n):
        value = base_solution[row]
        for column in range(rank):
            value = _point(
                value - inverse_u_columns[column][row] * core_solution[column]
            )
            counter.bump("per_rhs", 2)
        result.append(value)

    return tuple(result), SolveOperationCounts(
        precompute=counter.precompute,
        per_rhs=counter.per_rhs,
        band_matrix_nonzeros=sum(len(row) for row in band_rows),
        corner_rank=rank,
    )


def _neumann_candidate_step(
    band_rows: Sequence[Sequence[tuple[int, Any]]],
    term: Sequence[Any],
    width: int,
    counter: _OperationCounter,
) -> tuple[Any, ...]:
    n = len(band_rows)
    result: list[Any] = []
    for row in range(n):
        value = acb(0)
        for column, coefficient_ball in band_rows[row]:
            if column == row:
                continue
            coefficient = _point(coefficient_ball)
            value = _point(value - coefficient * term[column])
            counter.bump("per_rhs", 2)
        result.append(value)
    return tuple(result)


@dataclass(frozen=True)
class NormalizedSolveCertificate:
    """A posteriori certificate for one candidate solution of the full ``N``."""

    s: int
    t: int
    alpha: Fraction
    theta: Fraction
    band_width: int
    precision_bits: int
    radius_budget: Fraction
    candidate_method: str
    right_hand_side: tuple[tuple[Fraction, Fraction], ...]
    candidate_points: tuple[Any, ...]
    solution_boxes: tuple[Any, ...]
    residual_balls: tuple[Any, ...]
    residual_coordinate_upper: tuple[Fraction, ...]
    candidate_coordinate_upper: tuple[Fraction, ...]
    q_upper: Fraction
    inverse_norm_upper: Fraction
    woodbury_core_perturbation_upper: Fraction
    woodbury_core_inverse_norm_upper: Fraction
    delta_upper: Fraction
    residual_norm_upper: Fraction
    candidate_norm_upper: Fraction
    full_residual_upper: Fraction
    solution_error_upper: Fraction
    operations: SolveOperationCounts
    neumann_iterations: int | None
    backend_version: str
    flint_version: str

    def core_checks_hold(self) -> bool:
        finite = all(
            value.is_finite()
            for family in (
                self.candidate_points,
                self.solution_boxes,
                self.residual_balls,
            )
            for value in family
        )
        # Rechecking acb.abs_upper() after the working-precision context has
        # closed can produce a different (still valid) dyadic majorant.  Keep
        # the exact per-coordinate bounds computed inside that context so this
        # structural audit is precision-context independent.
        residual_recomputed = max(self.residual_coordinate_upper, default=Fraction(0))
        candidate_recomputed = max(self.candidate_coordinate_upper, default=Fraction(0))
        return (
            finite
            and all(point.is_exact() for point in self.candidate_points)
            and 0 <= self.q_upper < Fraction(1, 2)
            and self.inverse_norm_upper == 1 / (1 - self.q_upper)
            and self.woodbury_core_perturbation_upper
            == self.q_upper / (1 - self.q_upper)
            and self.woodbury_core_perturbation_upper < 1
            and self.woodbury_core_inverse_norm_upper
            == 1 / (1 - self.woodbury_core_perturbation_upper)
            and self.delta_upper >= 0
            and residual_recomputed == self.residual_norm_upper
            and candidate_recomputed == self.candidate_norm_upper
            and self.full_residual_upper
            == self.residual_norm_upper
            + self.delta_upper * self.candidate_norm_upper
            and self.solution_error_upper
            == self.full_residual_upper * self.inverse_norm_upper
            and all(
                box.contains(point)
                for box, point in zip(
                    self.solution_boxes, self.candidate_points, strict=True
                )
            )
            and all(
                _dyadic_fraction(box.real.rad()) >= self.solution_error_upper
                and _dyadic_fraction(box.imag.rad()) >= self.solution_error_upper
                for box in self.solution_boxes
            )
        )

    def radius_budget_is_met(self) -> bool:
        return self.solution_error_upper <= self.radius_budget

    def certificate_is_valid(self) -> bool:
        return self.core_checks_hold() and self.radius_budget_is_met()

    @property
    def status(self) -> str:
        return "COMPUTATIONALLY VERIFIED" if self.certificate_is_valid() else "FAILED"

    def summary_dict(self) -> dict[str, Any]:
        return {
            "schema_version": 1,
            "status": self.status,
            "scope": "normalized one-dimensional N=I+E solve only",
            "candidate_method": self.candidate_method,
            "s": self.s,
            "t": self.t,
            "alpha": str(self.alpha),
            "theta": str(self.theta),
            "band_width": self.band_width,
            "precision_bits": self.precision_bits,
            "radius_budget": str(self.radius_budget),
            "q_upper_dyadic": _dyadic_dict(self.q_upper),
            "inverse_norm_upper": str(self.inverse_norm_upper),
            "ordinary_band_diagonal_dominance_margin_lower": str(1 - self.q_upper),
            "woodbury_core_perturbation_upper": str(
                self.woodbury_core_perturbation_upper
            ),
            "woodbury_core_inverse_norm_upper": str(
                self.woodbury_core_inverse_norm_upper
            ),
            "woodbury_core_diagonal_dominance_margin_lower": str(
                1 - self.woodbury_core_perturbation_upper
            ),
            "delta_upper_dyadic": _dyadic_dict(self.delta_upper),
            "residual_norm_upper_dyadic": _dyadic_dict(self.residual_norm_upper),
            "candidate_norm_upper_dyadic": _dyadic_dict(self.candidate_norm_upper),
            "full_residual_upper_dyadic": _dyadic_dict(self.full_residual_upper),
            # Division by (1-q_upper) need not preserve a power-of-two
            # denominator, so this final exact rational is not labelled dyadic.
            "solution_error_upper": str(self.solution_error_upper),
            "core_checks_hold": self.core_checks_hold(),
            "radius_budget_is_met": self.radius_budget_is_met(),
            "operations": self.operations.to_dict(),
            "neumann_iterations": self.neumann_iterations,
            "backend": "python-flint/Arb",
            "backend_version": self.backend_version,
            "flint_version": self.flint_version,
        }

    def to_json(self) -> str:
        return json.dumps(self.summary_dict(), sort_keys=True, indent=2)


def _certificate_from_candidate(
    *,
    exact_rhs: tuple[tuple[Fraction, Fraction], ...],
    band_data: _NormalizedBandData,
    candidate: tuple[Any, ...],
    s: int,
    t: int,
    alpha: Fraction,
    band_width: int,
    precision_bits: int,
    radius_budget: Fraction,
    candidate_method: str,
    operations: SolveOperationCounts,
    neumann_iterations: int | None,
) -> NormalizedSolveCertificate:
    rhs_balls = tuple(_as_acb(value) for value in exact_rhs)
    residual: list[Any] = []
    for row in range(s):
        value = rhs_balls[row]
        for column, coefficient in band_data.rows[row]:
            value -= coefficient * candidate[column]
        residual.append(value)
    residual_balls = tuple(residual)
    residual_coordinate_upper = tuple(
        _acb_abs_upper(value) for value in residual_balls
    )
    candidate_coordinate_upper = tuple(_acb_abs_upper(value) for value in candidate)
    residual_norm = max(residual_coordinate_upper)
    candidate_norm = max(candidate_coordinate_upper)
    full_residual = residual_norm + band_data.delta_upper * candidate_norm
    inverse_norm = Fraction(1, 1) / (1 - band_data.q_upper)
    woodbury_core_perturbation = band_data.q_upper / (1 - band_data.q_upper)
    woodbury_core_inverse_norm = Fraction(1, 1) / (
        1 - woodbury_core_perturbation
    )
    solution_error = full_residual * inverse_norm
    error_arb = _as_arb(solution_error)
    solution_boxes = tuple(
        acb(
            point.real + arb(0, error_arb),
            point.imag + arb(0, error_arb),
        )
        for point in candidate
    )
    certificate = NormalizedSolveCertificate(
        s=s,
        t=t,
        alpha=alpha,
        theta=Fraction(t - s, s),
        band_width=band_width,
        precision_bits=precision_bits,
        radius_budget=radius_budget,
        candidate_method=candidate_method,
        right_hand_side=exact_rhs,
        candidate_points=candidate,
        solution_boxes=solution_boxes,
        residual_balls=residual_balls,
        residual_coordinate_upper=residual_coordinate_upper,
        candidate_coordinate_upper=candidate_coordinate_upper,
        q_upper=band_data.q_upper,
        inverse_norm_upper=inverse_norm,
        woodbury_core_perturbation_upper=woodbury_core_perturbation,
        woodbury_core_inverse_norm_upper=woodbury_core_inverse_norm,
        delta_upper=band_data.delta_upper,
        residual_norm_upper=residual_norm,
        candidate_norm_upper=candidate_norm,
        full_residual_upper=full_residual,
        solution_error_upper=solution_error,
        operations=operations,
        neumann_iterations=neumann_iterations,
        backend_version=_flint.__version__,
        flint_version=_flint.__FLINT_VERSION__,
    )
    if not certificate.core_checks_hold():
        raise NormalizedCertificationFailure(
            "the a-posteriori residual certificate failed an exact postcondition"
        )
    return certificate


def compute_normalized_banded_solve(
    right_hand_side: Sequence[ExactComplex],
    *,
    t: int,
    alpha: ExactReal = 2,
    band_width: int = 2,
    precision_bits: int = 160,
    radius_budget: ExactReal = Fraction(1, 1 << 50),
) -> NormalizedSolveCertificate:
    """Run the untrusted Woodbury/LU candidate and return its rigorous certificate."""

    _require_backend()
    exact_rhs = _normalise_input(right_hand_side)
    s = len(exact_rhs)
    exact_alpha = _fraction(alpha, "alpha")
    exact_budget = _fraction(radius_budget, "radius_budget")
    _validate_parameters(
        s=s,
        t=t,
        alpha=exact_alpha,
        band_width=band_width,
        precision_bits=precision_bits,
        radius_budget=exact_budget,
    )
    with _CONTEXT_LOCK:
        old_threads = ctx.threads
        try:
            ctx.threads = 1
            with ctx.workprec(precision_bits):
                band_data = _normalized_band_data(
                    s=s,
                    t=t,
                    alpha=exact_alpha,
                    band_width=band_width,
                )
                rhs_points = tuple(_as_acb(value) for value in exact_rhs)
                candidate, operations = _woodbury_candidate(
                    band_data.rows,
                    rhs_points,
                    band_width,
                )
                certificate = _certificate_from_candidate(
                    exact_rhs=exact_rhs,
                    band_data=band_data,
                    candidate=candidate,
                    s=s,
                    t=t,
                    alpha=exact_alpha,
                    band_width=band_width,
                    precision_bits=precision_bits,
                    radius_budget=exact_budget,
                    candidate_method="untrusted midpoint circular-banded Woodbury/LU",
                    operations=operations,
                    neumann_iterations=None,
                )
        finally:
            ctx.threads = old_threads
    return certificate


def certify_normalized_banded_solve(
    right_hand_side: Sequence[ExactComplex],
    *,
    t: int,
    alpha: ExactReal = 2,
    band_width: int = 2,
    precision_bits: int = 160,
    radius_budget: ExactReal = Fraction(1, 1 << 50),
) -> NormalizedSolveCertificate:
    """Return a strict normalized-solve certificate or raise on a budget miss."""

    certificate = compute_normalized_banded_solve(
        right_hand_side,
        t=t,
        alpha=alpha,
        band_width=band_width,
        precision_bits=precision_bits,
        radius_budget=radius_budget,
    )
    if not certificate.radius_budget_is_met():
        raise NormalizedRadiusBudgetNotMet(certificate)
    return certificate


@dataclass(frozen=True)
class SolverComparison:
    """One deterministic Woodbury/LU versus truncated-Neumann comparison."""

    banded_lu: NormalizedSolveCertificate
    neumann: NormalizedSolveCertificate
    max_neumann_iterations: int

    @property
    def neumann_budget_was_met(self) -> bool:
        return self.neumann.radius_budget_is_met()

    def summary_dict(self) -> dict[str, Any]:
        return {
            "schema_version": 1,
            "scope": "operation proxy; not timing or bit complexity",
            "banded_lu": self.banded_lu.summary_dict(),
            "neumann": self.neumann.summary_dict(),
            "max_neumann_iterations": self.max_neumann_iterations,
            "neumann_budget_was_met": self.neumann_budget_was_met,
        }

    def to_json(self) -> str:
        return json.dumps(self.summary_dict(), sort_keys=True, indent=2)


def compare_banded_lu_with_neumann(
    right_hand_side: Sequence[ExactComplex],
    *,
    t: int,
    alpha: ExactReal = 2,
    band_width: int = 2,
    precision_bits: int = 160,
    radius_budget: ExactReal = Fraction(1, 1 << 50),
    max_neumann_iterations: int = 128,
) -> SolverComparison:
    """Compare one factorized candidate with the published Neumann-series shape.

    The Neumann implementation uses the same finite ``E_w`` and certifies every
    candidate against the full ``N``.  It is a behavioral comparison, not a
    reproduction of the paper's complete fixed-point cost model.
    """

    if type(max_neumann_iterations) is not int or max_neumann_iterations < 1:
        raise NormalizedSolveScopeError(
            "max_neumann_iterations must be a positive integer"
        )
    banded = compute_normalized_banded_solve(
        right_hand_side,
        t=t,
        alpha=alpha,
        band_width=band_width,
        precision_bits=precision_bits,
        radius_budget=radius_budget,
    )
    exact_rhs = banded.right_hand_side
    s = banded.s
    with _CONTEXT_LOCK:
        old_threads = ctx.threads
        try:
            ctx.threads = 1
            with ctx.workprec(precision_bits):
                band_data = _normalized_band_data(
                    s=s,
                    t=t,
                    alpha=banded.alpha,
                    band_width=band_width,
                )
                term = tuple(_as_acb(value) for value in exact_rhs)
                partial = tuple(acb(0) for _ in range(s))
                counter = _OperationCounter()
                latest: NormalizedSolveCertificate | None = None
                for iteration in range(1, max_neumann_iterations + 1):
                    partial = tuple(
                        _point(value + addition)
                        for value, addition in zip(partial, term, strict=True)
                    )
                    counter.bump("per_rhs", s)
                    operations = SolveOperationCounts(
                        precompute=0,
                        per_rhs=counter.per_rhs,
                        band_matrix_nonzeros=s * (2 * band_width + 1),
                        corner_rank=0,
                    )
                    latest = _certificate_from_candidate(
                        exact_rhs=exact_rhs,
                        band_data=band_data,
                        candidate=partial,
                        s=s,
                        t=t,
                        alpha=banded.alpha,
                        band_width=band_width,
                        precision_bits=precision_bits,
                        radius_budget=banded.radius_budget,
                        candidate_method="midpoint truncated Neumann series",
                        operations=operations,
                        neumann_iterations=iteration,
                    )
                    if latest.radius_budget_is_met():
                        break
                    if iteration < max_neumann_iterations:
                        term = _neumann_candidate_step(
                            band_data.rows,
                            term,
                            band_width,
                            counter,
                        )
                assert latest is not None
        finally:
            ctx.threads = old_threads
    return SolverComparison(
        banded_lu=banded,
        neumann=latest,
        max_neumann_iterations=max_neumann_iterations,
    )


def _demo_rhs(s: int) -> tuple[tuple[Fraction, Fraction], ...]:
    return tuple(
        (Fraction((3 * index + 1) % 11 - 5, 7), Fraction(index % 5 - 2, 9))
        for index in range(s)
    )


def main() -> None:
    comparison = compare_banded_lu_with_neumann(
        _demo_rhs(31),
        t=41,
        alpha=2,
        band_width=2,
        precision_bits=160,
        radius_budget=Fraction(1, 1 << 50),
        max_neumann_iterations=96,
    )
    print(comparison.to_json())


if __name__ == "__main__":
    main()
