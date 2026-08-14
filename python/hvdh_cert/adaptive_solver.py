"""Bounded adaptive orchestration for the residual-certified sparse solver.

The driver never weakens the certificate.  It records every failed precision
or band-width attempt, returns only a certificate that meets the requested
radius, and otherwise raises with the complete failure ledger.  This is a
finite reliability mechanism, not the whole-level asymptotic fallback theorem.
"""

from __future__ import annotations

from dataclasses import dataclass
from fractions import Fraction
import json
from typing import Any, Sequence

from hvdh_cert.gaussian_resampling import ExactComplex, ExactReal
from hvdh_cert.normalized_banded_solve import (
    CandidateSolveFailure,
    NormalizedCertificationFailure,
    NormalizedSolveCertificate,
    compute_normalized_banded_solve,
)


@dataclass(frozen=True)
class AdaptiveAttempt:
    band_width: int
    precision_bits: int
    outcome: str
    solution_error_upper: Fraction | None
    arithmetic_error_upper: Fraction | None
    truncation_error_upper: Fraction | None
    detail: str | None

    def to_dict(self) -> dict[str, Any]:
        return {
            "band_width": self.band_width,
            "precision_bits": self.precision_bits,
            "outcome": self.outcome,
            "solution_error_upper": (
                str(self.solution_error_upper)
                if self.solution_error_upper is not None
                else None
            ),
            "arithmetic_error_upper": (
                str(self.arithmetic_error_upper)
                if self.arithmetic_error_upper is not None
                else None
            ),
            "truncation_error_upper": (
                str(self.truncation_error_upper)
                if self.truncation_error_upper is not None
                else None
            ),
            "detail": self.detail,
        }


@dataclass(frozen=True)
class AdaptiveSolveResult:
    certificate: NormalizedSolveCertificate
    attempts: tuple[AdaptiveAttempt, ...]

    def to_dict(self) -> dict[str, Any]:
        return {
            "schema_version": 1,
            "status": "COMPUTATIONALLY VERIFIED",
            "scope": "bounded adaptive orchestration of one normalized 1-D solve",
            "accepted_attempt": len(self.attempts),
            "attempts": [attempt.to_dict() for attempt in self.attempts],
            "certificate": self.certificate.summary_dict(),
        }

    def to_json(self) -> str:
        return json.dumps(self.to_dict(), indent=2, sort_keys=True)


class AdaptiveSolveFailure(NormalizedCertificationFailure):
    """Every attempt inside the caller's explicit work cap failed."""

    def __init__(self, attempts: tuple[AdaptiveAttempt, ...]) -> None:
        self.attempts = attempts
        super().__init__(
            "no residual-certified solve met the requested budget within "
            f"{len(attempts)} bounded attempts"
        )


def certify_adaptively(
    right_hand_side: Sequence[ExactComplex],
    *,
    t: int,
    alpha: ExactReal = 2,
    target_bits: int = 80,
    minimum_band_width: int = 0,
    maximum_band_width: int | None = None,
    initial_precision_bits: int | None = None,
    maximum_precision_bits: int | None = None,
) -> AdaptiveSolveResult:
    """Return the first accepted certificate within explicit finite work caps.

    Precision is increased when the certified retained-matrix residual exceeds
    the certified omitted-tail contribution.  Otherwise the band is widened.
    The heuristic affects only which candidate is tried next; acceptance still
    uses the full residual theorem.
    """

    if type(target_bits) is not int or target_bits < 1:
        raise ValueError("target_bits must be a positive integer")
    s = len(right_hand_side)
    collision_free_maximum = (s - 1) // 2
    if maximum_band_width is None:
        maximum_band_width = collision_free_maximum
    if (
        type(minimum_band_width) is not int
        or type(maximum_band_width) is not int
        or minimum_band_width < 0
        or maximum_band_width < minimum_band_width
        or maximum_band_width > collision_free_maximum
    ):
        raise ValueError("band-width caps must satisfy 0 <= min <= max < s/2")

    if initial_precision_bits is None:
        initial_precision_bits = max(64, target_bits + 32)
    if maximum_precision_bits is None:
        maximum_precision_bits = max(initial_precision_bits, 4 * target_bits + 64)
    if (
        type(initial_precision_bits) is not int
        or type(maximum_precision_bits) is not int
        or initial_precision_bits < 64
        or maximum_precision_bits < initial_precision_bits
    ):
        raise ValueError("precision caps must satisfy 64 <= initial <= maximum")

    radius_budget = Fraction(1, 1 << target_bits)
    attempts: list[AdaptiveAttempt] = []
    for width in range(minimum_band_width, maximum_band_width + 1):
        precision = initial_precision_bits
        while precision <= maximum_precision_bits:
            try:
                certificate = compute_normalized_banded_solve(
                    right_hand_side,
                    t=t,
                    alpha=alpha,
                    band_width=width,
                    precision_bits=precision,
                    radius_budget=radius_budget,
                )
            except (CandidateSolveFailure, NormalizedCertificationFailure) as error:
                attempts.append(
                    AdaptiveAttempt(
                        band_width=width,
                        precision_bits=precision,
                        outcome="candidate-or-certificate-failure",
                        solution_error_upper=None,
                        arithmetic_error_upper=None,
                        truncation_error_upper=None,
                        detail=f"{type(error).__name__}: {error}",
                    )
                )
                precision *= 2
                continue

            arithmetic_error = (
                certificate.residual_norm_upper * certificate.inverse_norm_upper
            )
            truncation_error = (
                certificate.delta_upper
                * certificate.candidate_norm_upper
                * certificate.inverse_norm_upper
            )
            outcome = "accepted" if certificate.certificate_is_valid() else "budget-miss"
            attempts.append(
                AdaptiveAttempt(
                    band_width=width,
                    precision_bits=precision,
                    outcome=outcome,
                    solution_error_upper=certificate.solution_error_upper,
                    arithmetic_error_upper=arithmetic_error,
                    truncation_error_upper=truncation_error,
                    detail=None,
                )
            )
            if certificate.certificate_is_valid():
                return AdaptiveSolveResult(certificate, tuple(attempts))

            # More precision can only target the retained-matrix arithmetic
            # contribution.  If the analytic tail dominates, widen the band.
            if arithmetic_error > truncation_error and precision < maximum_precision_bits:
                precision *= 2
                continue
            break

    raise AdaptiveSolveFailure(tuple(attempts))
