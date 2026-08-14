"""Focused regression for the independent dense-Arb normalized-solve oracle."""

from __future__ import annotations

import unittest

from hvdh_cert.validate_normalized_banded_solve import (
    full_validation_cases,
    representative_validation_cases,
    run_representative_validation,
)


class NormalizedBandedValidationTests(unittest.TestCase):
    def test_grid_sizes_are_fixed(self) -> None:
        self.assertEqual(len(full_validation_cases()), 90)
        self.assertEqual(len(representative_validation_cases()), 6)

    def test_representative_dense_oracle_validation(self) -> None:
        summary = run_representative_validation()
        self.assertTrue(summary.passed, summary.to_json())
        self.assertEqual(summary.attempted, 6)
        self.assertEqual(summary.accepted, 6)
        self.assertEqual(summary.dense_solve_successes, 6)
        self.assertEqual(summary.box_containment_passes, 6)
        self.assertEqual(summary.solution_error_bound_passes, 6)
        self.assertEqual(summary.residual_bound_passes, 6)
        self.assertEqual(summary.delta_bound_passes, 6)
        self.assertEqual(summary.q_bound_passes, 6)
        self.assertEqual(summary.failures, ())


if __name__ == "__main__":
    unittest.main()
