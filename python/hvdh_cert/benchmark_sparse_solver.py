"""Finite scaling benchmark for the sparse certified normalized solver.

The timing and ``tracemalloc`` numbers are diagnostics, not complexity proofs.
The structural counts are exact for the Python data layout.  In particular,
``stored_band_entries = s(2w+1)`` replaces the former dense ``s^2`` matrix.
"""

from __future__ import annotations

from fractions import Fraction
import json
from time import perf_counter
import tracemalloc
from typing import Any

from hvdh_cert.normalized_banded_solve import compute_normalized_banded_solve


CASES = (
    (31, 41),
    (63, 80),
    (127, 160),
    (255, 319),
)


def _rhs(s: int) -> tuple[tuple[Fraction, Fraction], ...]:
    return tuple(
        (
            Fraction((7 * index + 3) % 19 - 9, 23),
            Fraction((11 * index + 5) % 17 - 8, 29),
        )
        for index in range(s)
    )


def run_benchmark() -> dict[str, Any]:
    records: list[dict[str, Any]] = []
    for s, t in CASES:
        tracemalloc.start()
        started = perf_counter()
        certificate = compute_normalized_banded_solve(
            _rhs(s),
            t=t,
            alpha=2,
            band_width=3,
            precision_bits=224,
            radius_budget=1,
        )
        elapsed = perf_counter() - started
        _, peak_python_bytes = tracemalloc.get_traced_memory()
        tracemalloc.stop()
        if not certificate.core_checks_hold():
            raise RuntimeError(f"certificate failed for s={s}, t={t}")
        records.append(
            {
                "s": s,
                "t": t,
                "band_width": certificate.band_width,
                "stored_band_entries": certificate.operations.band_matrix_nonzeros,
                "dense_entries_avoided": s * s - certificate.operations.band_matrix_nonzeros,
                "corner_rank": certificate.operations.corner_rank,
                "candidate_precompute_ops": certificate.operations.precompute,
                "candidate_per_rhs_ops": certificate.operations.per_rhs,
                "elapsed_seconds": elapsed,
                "peak_traced_python_bytes": peak_python_bytes,
                "certificate_status": certificate.status,
            }
        )
    return {
        "schema_version": 1,
        "status": "COMPUTATIONALLY VERIFIED",
        "scope": (
            "finite sparse-layout scaling diagnostic; wall time and tracemalloc "
            "are not a bit-complexity or native-FLINT-memory theorem"
        ),
        "records": records,
    }


def main() -> None:
    print(json.dumps(run_benchmark(), indent=2, sort_keys=True))


if __name__ == "__main__":
    main()
