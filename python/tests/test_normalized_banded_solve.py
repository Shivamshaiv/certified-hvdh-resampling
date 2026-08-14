"""Deterministic tests for the certified normalized circular-band solve."""

from __future__ import annotations

from fractions import Fraction
import unittest
from unittest.mock import patch

from flint import acb

import hvdh_cert.normalized_banded_solve as normalized_backend
from hvdh_cert.normalized_banded_solve import (
    NormalizedRadiusBudgetNotMet,
    NormalizedSolveScopeError,
    certify_normalized_banded_solve,
    compare_banded_lu_with_neumann,
    compute_normalized_banded_solve,
)
from hvdh_cert.normalized_banded_sweep import run_sweep


def _rhs(s: int):
    return tuple(
        (Fraction((5 * index + 2) % 13 - 6, 11), Fraction(index % 7 - 3, 17))
        for index in range(s)
    )


class NormalizedBandedSolveTests(unittest.TestCase):
    def test_banded_lu_certificate_moderate_case(self) -> None:
        certificate = certify_normalized_banded_solve(
            _rhs(31),
            t=41,
            alpha=2,
            band_width=2,
            precision_bits=160,
            radius_budget=Fraction(1, 1 << 50),
        )
        self.assertTrue(certificate.certificate_is_valid())
        self.assertLess(certificate.q_upper, Fraction(1, 2))
        self.assertLess(certificate.woodbury_core_perturbation_upper, 1)
        self.assertGreater(
            1 - certificate.woodbury_core_perturbation_upper,
            0,
        )
        self.assertEqual(certificate.operations.corner_rank, 4)
        self.assertEqual(certificate.operations.band_matrix_nonzeros, 155)
        self.assertGreater(certificate.operations.precompute, 0)
        self.assertGreater(certificate.operations.per_rhs, 0)

    def test_sparse_layout_has_exact_linear_band_storage(self) -> None:
        certificate = compute_normalized_banded_solve(
            _rhs(127),
            t=160,
            alpha=2,
            band_width=3,
            precision_bits=192,
            radius_budget=1,
        )
        self.assertTrue(certificate.core_checks_hold())
        self.assertEqual(certificate.operations.band_matrix_nonzeros, 127 * 7)
        self.assertEqual(certificate.operations.corner_rank, 6)
        self.assertLess(certificate.operations.band_matrix_nonzeros, 127**2 // 10)

    def test_lemma_46_endpoint_is_certified(self) -> None:
        certificate = compute_normalized_banded_solve(
            _rhs(4),
            t=5,
            alpha=2,
            band_width=1,
            precision_bits=160,
            radius_budget=1,
        )
        self.assertTrue(certificate.certificate_is_valid())
        self.assertEqual(certificate.alpha * certificate.alpha * certificate.theta, 1)

    def test_two_band_width_certificates_overlap(self) -> None:
        values = _rhs(31)
        width_two = compute_normalized_banded_solve(
            values,
            t=41,
            alpha=2,
            band_width=2,
            precision_bits=192,
            radius_budget=1,
        )
        width_three = compute_normalized_banded_solve(
            values,
            t=41,
            alpha=2,
            band_width=3,
            precision_bits=192,
            radius_budget=1,
        )
        self.assertLess(width_three.delta_upper, width_two.delta_upper)
        self.assertTrue(
            all(
                left.overlaps(right)
                for left, right in zip(
                    width_two.solution_boxes,
                    width_three.solution_boxes,
                    strict=True,
                )
            )
        )

    def test_neumann_behavior_and_operation_counts(self) -> None:
        comparison = compare_banded_lu_with_neumann(
            _rhs(31),
            t=41,
            alpha=2,
            band_width=2,
            precision_bits=160,
            radius_budget=Fraction(1, 1 << 45),
            max_neumann_iterations=96,
        )
        self.assertTrue(comparison.banded_lu.certificate_is_valid())
        self.assertTrue(comparison.neumann_budget_was_met)
        self.assertIsNotNone(comparison.neumann.neumann_iterations)
        self.assertGreater(comparison.neumann.neumann_iterations, 1)
        self.assertEqual(comparison.neumann.operations.precompute, 0)
        self.assertGreater(comparison.neumann.operations.per_rhs, 0)

    def test_neumann_iteration_cap_preserves_failure(self) -> None:
        comparison = compare_banded_lu_with_neumann(
            _rhs(31),
            t=41,
            alpha=2,
            band_width=2,
            precision_bits=160,
            radius_budget=Fraction(1, 1 << 45),
            max_neumann_iterations=2,
        )
        self.assertTrue(comparison.banded_lu.certificate_is_valid())
        self.assertFalse(comparison.neumann_budget_was_met)
        self.assertEqual(comparison.neumann.neumann_iterations, 2)
        self.assertEqual(comparison.neumann.status, "FAILED")

    def test_deterministic_moderate_sweep(self) -> None:
        records = run_sweep()
        self.assertEqual(len(records), 3)
        expected = (
            (31, 41, 3_144, 841, 5, 1_643, 4),
            (47, 61, 4_728, 1_241, 5, 2_491, 4),
            (63, 80, 6_312, 1_641, 5, 3_339, 4),
        )
        for record, expected_row in zip(records, expected, strict=True):
            with self.subTest(s=record["s"], t=record["t"]):
                self.assertTrue(record["lu_valid"])
                self.assertTrue(record["neumann_valid"])
                self.assertEqual(
                    (
                        record["s"],
                        record["t"],
                        record["lu_precompute_ops"],
                        record["lu_per_rhs_ops"],
                        record["neumann_iterations"],
                        record["neumann_per_rhs_ops"],
                        record["operation_proxy_crossover_rhs"],
                    ),
                    expected_row,
                )

    def test_sharp_tail_improves_but_too_narrow_band_still_has_a_limit(self) -> None:
        certificate = compute_normalized_banded_solve(
            _rhs(31),
            t=41,
            alpha=2,
            band_width=1,
            precision_bits=160,
            radius_budget=Fraction(1, 1 << 80),
        )
        self.assertTrue(certificate.core_checks_hold())
        self.assertLess(certificate.solution_error_upper, Fraction(1, 1 << 40))
        self.assertFalse(certificate.radius_budget_is_met())
        with self.assertRaises(NormalizedRadiusBudgetNotMet):
            certify_normalized_banded_solve(
                _rhs(31),
                t=41,
                alpha=2,
                band_width=1,
                precision_bits=160,
                radius_budget=Fraction(1, 1 << 80),
            )

    def test_bad_untrusted_candidate_is_exposed_by_residual(self) -> None:
        def zero_candidate(rows, right_hand_side, width):
            return (
                tuple(acb(0) for _ in right_hand_side),
                normalized_backend.SolveOperationCounts(
                    precompute=0,
                    per_rhs=0,
                    band_matrix_nonzeros=len(rows) * (2 * width + 1),
                    corner_rank=2 * width,
                ),
            )

        with patch.object(
            normalized_backend,
            "_woodbury_candidate",
            side_effect=zero_candidate,
        ):
            certificate = compute_normalized_banded_solve(
                _rhs(31),
                t=41,
                alpha=2,
                band_width=2,
                precision_bits=160,
                radius_budget=Fraction(1, 1 << 20),
            )
        self.assertTrue(certificate.core_checks_hold())
        self.assertFalse(certificate.radius_budget_is_met())
        self.assertGreater(certificate.residual_norm_upper, Fraction(1, 10))

    def test_scope_rejections(self) -> None:
        with self.assertRaises(NormalizedSolveScopeError):
            compute_normalized_banded_solve(
                _rhs(10),
                t=13,
                alpha=2,
                band_width=5,
            )
        with self.assertRaises(NormalizedSolveScopeError):
            compute_normalized_banded_solve(
                _rhs(10),
                t=11,
                alpha=2,
                band_width=2,
            )


if __name__ == "__main__":
    unittest.main()
