"""Deterministic operation-proxy sweep for the normalized HvdH solvers."""

from __future__ import annotations

from dataclasses import dataclass
from fractions import Fraction
import json
from typing import Any

from hvdh_cert.normalized_banded_solve import (
    _demo_rhs,
    compare_banded_lu_with_neumann,
)


@dataclass(frozen=True)
class SweepCase:
    s: int
    t: int
    band_width: int
    budget_bits: int


CASES = (
    SweepCase(31, 41, 3, 100),
    SweepCase(47, 61, 3, 90),
    SweepCase(63, 80, 3, 80),
)


def _amortization_crossover(precompute: int, lu_rhs: int, neumann_rhs: int) -> int | None:
    """Least RHS count where the operation proxy favors factorization."""

    saving = neumann_rhs - lu_rhs
    if saving <= 0:
        return None
    return precompute // saving + 1


def run_sweep() -> list[dict[str, Any]]:
    records: list[dict[str, Any]] = []
    for case in CASES:
        comparison = compare_banded_lu_with_neumann(
            _demo_rhs(case.s),
            t=case.t,
            alpha=2,
            band_width=case.band_width,
            precision_bits=192,
            radius_budget=Fraction(1, 1 << case.budget_bits),
            max_neumann_iterations=128,
        )
        lu_ops = comparison.banded_lu.operations
        neumann_ops = comparison.neumann.operations
        records.append(
            {
                "s": case.s,
                "t": case.t,
                "alpha": 2,
                "band_width": case.band_width,
                "budget_bits": case.budget_bits,
                "lu_valid": comparison.banded_lu.certificate_is_valid(),
                "lu_precompute_ops": lu_ops.precompute,
                "lu_per_rhs_ops": lu_ops.per_rhs,
                "neumann_valid": comparison.neumann.certificate_is_valid(),
                "neumann_iterations": comparison.neumann.neumann_iterations,
                "neumann_per_rhs_ops": neumann_ops.per_rhs,
                "operation_proxy_crossover_rhs": _amortization_crossover(
                    lu_ops.precompute,
                    lu_ops.per_rhs,
                    neumann_ops.per_rhs,
                ),
                "warning": "operation proxy only; excludes matrix construction, certification, and bit costs",
            }
        )
    return records


def main() -> None:
    print(json.dumps(run_sweep(), sort_keys=True, indent=2))


if __name__ == "__main__":
    main()
