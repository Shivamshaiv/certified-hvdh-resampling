"""Regression tests for the independent complete Gaussian-composition replay."""

from __future__ import annotations

import copy
import os
from pathlib import Path
import unittest

from hvdh_cert.validate_cpp_gaussian_composition import (
    ReplayFailure,
    load_record_from_program,
    validate_record,
)


def _emitter_path() -> Path | None:
    configured = os.environ.get("PNM_GAUSSIAN_COMPOSITION_REPLAY")
    root = Path(__file__).resolve().parents[2]
    candidates = [] if configured is None else [Path(configured)]
    candidates.extend(
        [
            root / "build-arb" / "pnm_gaussian_composition_replay",
            root / "build-release-final" / "pnm_gaussian_composition_replay",
            root / "build" / "pnm_gaussian_composition_replay",
            root / "build-arb" / "pnm_gaussian_composition_replay.exe",
            root / "build-release-final" / "pnm_gaussian_composition_replay.exe",
            root / "build" / "pnm_gaussian_composition_replay.exe",
        ]
    )
    return next((candidate for candidate in candidates if candidate.is_file()), None)


class GaussianCompositionReplayTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls) -> None:
        binary = _emitter_path()
        if binary is None:
            raise unittest.SkipTest(
                "build pnm_gaussian_composition_replay to run cross-language tests"
            )
        runner = None
        binary_argument = str(binary)
        if os.name == "nt" and binary.suffix.lower() != ".exe":
            resolved = binary.resolve()
            drive = resolved.drive.rstrip(":").lower()
            relative = str(resolved)[len(resolved.drive) :].lstrip("\\/")
            posix_relative = relative.replace("\\", "/")
            binary_argument = f"/mnt/{drive}/{posix_relative}"
            runner = "wsl.exe"
        cls.record = load_record_from_program(binary_argument, runner)
        cls.summary = validate_record(cls.record)

    def test_complete_record_passes(self) -> None:
        self.assertEqual(self.summary["status"], "COMPUTATIONALLY VERIFIED")
        self.assertEqual(len(self.summary["cases"]), 5)
        self.assertEqual(
            {case["band_width"] for case in self.summary["cases"]},
            {0, 1, 2, 3},
        )

    def test_operator_order_mutation_is_rejected(self) -> None:
        mutated = copy.deepcopy(self.record)
        mutated["operator_order"][1], mutated["operator_order"][2] = (
            mutated["operator_order"][2],
            mutated["operator_order"][1],
        )
        with self.assertRaises(ReplayFailure):
            validate_record(mutated)

    def test_even_tie_mutation_is_rejected(self) -> None:
        mutated = copy.deepcopy(self.record)
        even = next(case for case in mutated["cases"] if case["profile"] == "even_s")
        even["centered_remainders"][even["source"] // 2] = str(even["source"] // 2)
        with self.assertRaises(ReplayFailure):
            validate_record(mutated)

    def test_normalized_candidate_mutation_is_rejected(self) -> None:
        mutated = copy.deepcopy(self.record)
        case = mutated["cases"][1]
        coordinate = case["normalized_candidate"][0]
        coordinate["real_scaled"] = str(
            int(coordinate["real_scaled"]) + (1 << (case["precision"] - 3))
        )
        with self.assertRaises(ReplayFailure):
            validate_record(mutated)

    def test_d0_ingredient_mutation_is_rejected(self) -> None:
        mutated = copy.deepcopy(self.record)
        case = next(case for case in mutated["cases"] if case["name"] == "w0_strong")
        weight = case["diagonal_weights"][0]
        # At centered remainder zero the exact scaled D0 value is exactly 256.
        # Forge it by three ULPs, then consistently replay the downstream half,
        # product, and Ps^-1 coordinate.  Structural replay therefore passes;
        # only the independent exact Arb D0 check can expose the substitution.
        weight_scaled = int(weight["real_scaled"]) + 3
        weight["real_scaled"] = str(weight_scaled)
        candidate = case["normalized_candidate"][0]
        one = 1 << case["precision"]

        def truncate_toward_zero(value: int, denominator: int) -> int:
            magnitude = abs(value) // denominator
            return -magnitude if value < 0 else magnitude

        real = truncate_toward_zero(int(candidate["real_scaled"]), 2)
        imaginary = truncate_toward_zero(int(candidate["imag_scaled"]), 2)
        output_index = (case["target"] * 0) % case["source"]
        case["output"][output_index] = {
            "real_scaled": str(truncate_toward_zero(weight_scaled * real, one)),
            "imag_scaled": str(
                truncate_toward_zero(weight_scaled * imaginary, one)
            ),
        }
        with self.assertRaises(ReplayFailure):
            validate_record(mutated)

    def test_ps_inverse_output_mutation_is_rejected(self) -> None:
        mutated = copy.deepcopy(self.record)
        output = mutated["cases"][3]["output"]
        output[0], output[1] = output[1], output[0]
        with self.assertRaises(ReplayFailure):
            validate_record(mutated)


if __name__ == "__main__":
    unittest.main()
