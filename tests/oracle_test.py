#!/usr/bin/env python3
"""Black-box randomized oracle tests for pnm_mul.

Python's bigint is deliberately confined to tests and is never linked into the
production implementation or counted in its complexity.
"""

from __future__ import annotations

import argparse
from pathlib import Path
import random
import subprocess


def run(binary: Path, program_arguments: list[str], a: int, b: int) -> int:
    completed = subprocess.run(
        [str(binary), *program_arguments, format(a, "x"), format(b, "x")],
        check=True,
        text=True,
        capture_output=True,
    )
    return int(completed.stdout.strip(), 16)


def main() -> int:
    parser = argparse.ArgumentParser()
    parser.add_argument("--binary", type=Path, required=True)
    parser.add_argument("--cases", type=int, default=250)
    parser.add_argument("--max-bits", type=int, default=4096)
    parser.add_argument(
        "--program-arg",
        action="append",
        default=[],
        help="argument passed to the multiplication executable before the operands",
    )
    args = parser.parse_args()

    rng = random.Random(0x4E4C4F474E)
    edge_sizes = [0, 1, 2, 31, 32, 33, 63, 64, 65, 127, 128, 129, 255, 256, 257]
    sizes = [size for size in edge_sizes if size <= args.max_bits]
    sizes += [rng.randint(0, args.max_bits) for _ in range(args.cases)]
    for index, bits in enumerate(sizes):
        a = rng.getrandbits(bits)
        b = rng.getrandbits(rng.randint(0, args.max_bits))
        actual = run(args.binary, args.program_arg, a, b)
        expected = a * b
        if actual != expected:
            raise AssertionError(
                f"case {index}: mismatch for {bits}-bit input\n"
                f"a={a:x}\nb={b:x}\nactual={actual:x}\nexpected={expected:x}"
            )
    print(f"Python oracle: PASS ({len(sizes)} products, max {args.max_bits} bits)")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
