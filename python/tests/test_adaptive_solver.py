"""Tests for bounded adaptive certificate orchestration."""

from __future__ import annotations

from fractions import Fraction
import unittest

from hvdh_cert.adaptive_solver import AdaptiveSolveFailure, certify_adaptively


def _rhs(s: int):
    return tuple(
        (Fraction((5 * index + 2) % 13 - 6, 11), Fraction(index % 7 - 3, 17))
        for index in range(s)
    )


class AdaptiveSolverTests(unittest.TestCase):
    def test_adaptive_driver_widens_band_until_certificate_passes(self) -> None:
        result = certify_adaptively(
            _rhs(31),
            t=41,
            alpha=2,
            target_bits=50,
            maximum_band_width=4,
            initial_precision_bits=96,
            maximum_precision_bits=384,
        )
        self.assertTrue(result.certificate.certificate_is_valid())
        self.assertGreater(len(result.attempts), 1)
        self.assertEqual(result.attempts[-1].outcome, "accepted")
        self.assertTrue(
            any(attempt.outcome == "budget-miss" for attempt in result.attempts[:-1])
        )

    def test_explicit_work_cap_preserves_failure_ledger(self) -> None:
        with self.assertRaises(AdaptiveSolveFailure) as context:
            certify_adaptively(
                _rhs(31),
                t=41,
                alpha=2,
                target_bits=160,
                maximum_band_width=1,
                initial_precision_bits=192,
                maximum_precision_bits=192,
            )
        attempts = context.exception.attempts
        self.assertEqual(len(attempts), 2)
        self.assertTrue(all(attempt.outcome == "budget-miss" for attempt in attempts))

    def test_invalid_caps_are_rejected_before_work(self) -> None:
        with self.assertRaises(ValueError):
            certify_adaptively(_rhs(10), t=13, maximum_band_width=5)
        with self.assertRaises(ValueError):
            certify_adaptively(_rhs(10), t=13, target_bits=0)
