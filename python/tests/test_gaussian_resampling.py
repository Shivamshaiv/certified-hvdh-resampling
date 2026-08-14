"""Deterministic tests for the reduced HvdH Gaussian-resampling component."""

from __future__ import annotations

from fractions import Fraction
import unittest

from flint import ctx

from hvdh_cert.gaussian_resampling import (
    ParameterScopeError,
    RadiusBudgetNotMet,
    certify_resampled_dft,
    compute_resampled_dft,
    direct_dft,
)


class GaussianResamplingTests(unittest.TestCase):
    def test_direct_dft_constant_vector(self) -> None:
        result = direct_dft((3, 3, 3), precision_bits=128)
        self.assertTrue(result[0].contains(3))
        self.assertTrue(result[1].contains(0))
        self.assertTrue(result[2].contains(0))

    def test_small_complex_reconstruction(self) -> None:
        values = (
            (Fraction(1, 3), Fraction(-2, 5)),
            (Fraction(7, 4), Fraction(1, 9)),
            (Fraction(-5, 6), Fraction(3, 7)),
        )
        certificate = certify_resampled_dft(
            values,
            t=4,
            alpha=2,
            half_width=4,
            precision_bits=160,
            radius_budget=Fraction(1, 1 << 80),
        )
        self.assertTrue(certificate.certificate_is_valid())
        self.assertEqual(certificate.selected_rows, (0, 1, 3))
        self.assertEqual(certificate.status, "COMPUTATIONALLY VERIFIED")

    def test_paper_figure_parameters(self) -> None:
        values = tuple(
            (Fraction(j * j - 2 * j + 3, 13), Fraction(j - 4, 17))
            for j in range(10)
        )
        certificate = certify_resampled_dft(
            values,
            t=13,
            alpha=2,
            half_width=4,
            precision_bits=160,
            radius_budget=Fraction(1, 1 << 80),
        )
        self.assertTrue(certificate.certificate_is_valid())
        self.assertEqual(certificate.selected_rows, (0, 1, 3, 4, 5, 7, 8, 9, 10, 12))
        self.assertLessEqual(
            certificate.max_candidate_radius_upper,
            certificate.radius_budget,
        )

    def test_truncation_refinement_reduces_tail_bound(self) -> None:
        values = (1, -2, 5)
        coarse = compute_resampled_dft(
            values,
            t=4,
            alpha=2,
            half_width=2,
            precision_bits=192,
            radius_budget=1,
        )
        fine = compute_resampled_dft(
            values,
            t=4,
            alpha=2,
            half_width=3,
            precision_bits=192,
            radius_budget=1,
        )
        self.assertLess(
            fine.max_gaussian_tail_upper,
            coarse.max_gaussian_tail_upper,
        )
        self.assertTrue(coarse.core_checks_hold())
        self.assertTrue(fine.core_checks_hold())

    def test_too_short_tail_is_rigorous_but_misses_budget(self) -> None:
        values = (1, -2, 5)
        coarse = compute_resampled_dft(
            values,
            t=4,
            alpha=2,
            half_width=0,
            precision_bits=128,
            radius_budget=Fraction(1, 1 << 20),
        )
        self.assertTrue(coarse.core_checks_hold())
        self.assertFalse(coarse.radius_budget_is_met())
        with self.assertRaises(RadiusBudgetNotMet) as caught:
            certify_resampled_dft(
                values,
                t=4,
                alpha=2,
                half_width=0,
                precision_bits=128,
                radius_budget=Fraction(1, 1 << 20),
            )
        self.assertTrue(caught.exception.certificate.core_checks_hold())

    def test_scope_rejections(self) -> None:
        cases = (
            ((1, 2, 3), 6, 2, "coprime"),
            ((1,) * 10, 11, 2, "stability"),
        )
        for values, t, alpha, label in cases:
            with self.subTest(label=label), self.assertRaises(ParameterScopeError):
                compute_resampled_dft(values, t=t, alpha=alpha)
        with self.assertRaises(TypeError):
            compute_resampled_dft((1.0, 2, 3), t=4, alpha=2)

    def test_global_flint_context_is_restored(self) -> None:
        old_precision = ctx.prec
        old_threads = ctx.threads
        certify_resampled_dft(
            (1, 2, 3),
            t=4,
            alpha=2,
            half_width=4,
            precision_bits=128,
            radius_budget=Fraction(1, 1 << 60),
        )
        self.assertEqual(ctx.prec, old_precision)
        self.assertEqual(ctx.threads, old_threads)


if __name__ == "__main__":
    unittest.main()
