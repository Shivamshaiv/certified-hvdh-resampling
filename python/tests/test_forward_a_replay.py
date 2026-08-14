"""Regression tests for the independent sharp forward-Gaussian replay."""

from __future__ import annotations

import copy
import os
from pathlib import Path
import unittest

from hvdh_cert.validate_cpp_forward_a import (
    PINNED_FLINT_VERSION,
    PINNED_PYTHON_FLINT_VERSION,
    ReplayFailure,
    load_record_from_program,
    validate_record,
)


def _emitter_path() -> Path | None:
    configured = os.environ.get("PNM_FORWARD_A_REPLAY")
    root = Path(__file__).resolve().parents[2]
    candidates = [] if configured is None else [Path(configured)]
    candidates.extend(
        [
            root / "build-arb" / "pnm_forward_a_replay",
            root / "build-release-final" / "pnm_forward_a_replay",
            root / "build-release" / "pnm_forward_a_replay",
            root / "build-replay" / "pnm_forward_a_replay",
            root / "build" / "pnm_forward_a_replay",
            root / "build-arb" / "pnm_forward_a_replay.exe",
            root / "build-release-final" / "pnm_forward_a_replay.exe",
            root / "build-release" / "pnm_forward_a_replay.exe",
            root / "build-replay" / "pnm_forward_a_replay.exe",
            root / "build" / "pnm_forward_a_replay.exe",
        ]
    )
    return next((candidate for candidate in candidates if candidate.is_file()), None)


class ForwardAReplayTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls) -> None:
        binary = _emitter_path()
        if binary is None:
            raise unittest.SkipTest(
                "build pnm_forward_a_replay to run cross-language tests"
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
        self.assertEqual(self.summary["python_flint_version"], PINNED_PYTHON_FLINT_VERSION)
        self.assertEqual(self.summary["flint_version"], PINNED_FLINT_VERSION)
        self.assertEqual(len(self.summary["cases"]), 4)
        self.assertEqual(
            {
                (case["precision"], case["source"], case["target"])
                for case in self.summary["cases"]
            },
            {(104, 5, 8), (104, 7, 16), (256, 5, 8), (256, 7, 16)},
        )

    def test_open_cutoff_count_mutation_is_rejected(self) -> None:
        mutated = copy.deepcopy(self.record)
        case = next(item for item in mutated["cases"] if item["name"] == "p256_s5_t8")
        # Row zero has equality at both +/-m and must omit both endpoints.
        case["q_per_target"][0] += 1
        with self.assertRaises(ReplayFailure):
            validate_record(mutated)

    def test_cutoff_convention_mutation_is_rejected(self) -> None:
        mutated = copy.deepcopy(self.record)
        mutated["cutoff"] = "abs(target*j-remainder)<=m*target"
        with self.assertRaises(ReplayFailure):
            validate_record(mutated)

    def test_sharp_error_ledger_mutation_is_rejected(self) -> None:
        mutated = copy.deepcopy(self.record)
        trace = mutated["cases"][0]["trace"]
        trace["maximum_source_coefficient_error_units"] = str(
            int(trace["maximum_source_coefficient_error_units"]) + 1
        )
        with self.assertRaises(ReplayFailure):
            validate_record(mutated)

    def test_norm_cap_mutation_is_rejected(self) -> None:
        mutated = copy.deepcopy(self.record)
        trace = mutated["cases"][2]["trace"]
        trace["source_map_norm_upper_units"] = str(
            int(trace["source_map_norm_upper_units"]) - 1
        )
        with self.assertRaises(ReplayFailure):
            validate_record(mutated)

    def test_deterministic_input_mutation_is_rejected(self) -> None:
        mutated = copy.deepcopy(self.record)
        coordinate = mutated["cases"][1]["input"][0]
        coordinate["imag_scaled"] = str(int(coordinate["imag_scaled"]) + 1)
        with self.assertRaises(ReplayFailure):
            validate_record(mutated)

    def test_full_periodic_output_mutation_is_rejected(self) -> None:
        mutated = copy.deepcopy(self.record)
        case = next(item for item in mutated["cases"] if item["name"] == "p256_s7_t16")
        radius = int(case["trace"]["output_error_units"])
        coordinate = case["output"][3]
        coordinate["real_scaled"] = str(
            int(coordinate["real_scaled"]) + 8 * radius
        )
        with self.assertRaises(ReplayFailure):
            validate_record(mutated)


if __name__ == "__main__":
    unittest.main()
