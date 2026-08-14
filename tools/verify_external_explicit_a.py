#!/usr/bin/env python3
"""Independently verify arithmetic quoted by the supplied explicit-A report.

This script deliberately does not claim to verify the unavailable commit's
primitive budgets or source-to-machine-model refinement.
"""

from __future__ import annotations


def main() -> int:
    ledger = 1152 + 768 + 2 + 128 + 1 + 1 + 1
    assert ledger == 2053
    additive = ledger << 4096
    dyadic = 1 << 4108
    assert additive < dyadic
    assert additive * 4096 == dyadic * 2053

    assert 3456 * 5000 < 4999 * 3457
    assert 4999 * 3457 - 3456 * 5000 == 1543

    coarse = 5000 * additive
    exact = 3457 * additive
    assert exact < coarse
    assert exact * 5000 == coarse * 3457
    exact_decimal = str(exact)
    assert len(exact_decimal) == 1240
    assert exact_decimal.startswith("7412258701331935646695347865304951617158")
    assert exact_decimal.endswith("7587401321836225895932384414385890656256")

    assert 257 / 256 + 27 / 256 == 71 / 64
    # Exact integer form of 2^(-7/256) < 63/64.
    assert 64**256 < 63**256 * 2**7

    print(
        "external explicit-A arithmetic: PASS; "
        "source/model budgets remain UNVERIFIED"
    )
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
