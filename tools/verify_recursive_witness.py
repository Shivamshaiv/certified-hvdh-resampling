#!/usr/bin/env python3
"""Black-box exact oracle for the finite self-recursive Section-5 witness."""

from __future__ import annotations

import argparse
from pathlib import Path
import subprocess


MASK64 = (1 << 64) - 1


def deterministic_value(bits: int, seed: int) -> int:
    """Reproduce the dependency-free uint64 xorshift fixture used by C++."""
    if bits == 0:
        return 0
    value = 1 << (bits - 1)
    seed &= MASK64
    for index in range(bits - 1):
        seed ^= (seed << 13) & MASK64
        seed &= MASK64
        seed ^= seed >> 7
        seed &= MASK64
        seed ^= (seed << 17) & MASK64
        seed &= MASK64
        if seed & 1:
            value |= 1 << index
    return value


def main() -> int:
    parser = argparse.ArgumentParser()
    parser.add_argument("--binary", required=True, type=Path)
    args = parser.parse_args()

    lhs = deterministic_value(800, 0x452821E638D01377)
    rhs = deterministic_value(797, 0xBE5466CF34E90C6C)
    completed = subprocess.run(
        [str(args.binary), "--section5-recursive", f"{lhs:x}", f"{rhs:x}"],
        check=True,
        capture_output=True,
        text=True,
        timeout=1100,
    )
    actual = int(completed.stdout.strip(), 16)
    expected = lhs * rhs
    if actual != expected:
        raise AssertionError("finite recursive Section-5 product disagrees with Python")

    required = (
        "section5-recursive theorem_profile=false",
        "attempted=2",
        "accepted=2",
        "recursive_accepted=1",
        "max_depth=2",
        "strict_descent=PASS",
        "non_theorem=PASS",
    )
    missing = [token for token in required if token not in completed.stderr]
    if missing:
        raise AssertionError(
            "recursive witness trace omitted required evidence: "
            + ", ".join(missing)
            + "\nstderr:\n"
            + completed.stderr
        )

    print(
        "Recursive Section-5 Python oracle: PASS "
        "(800x797-bit root; one strict nested Section-5 call)"
    )
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
