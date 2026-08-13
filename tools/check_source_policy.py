#!/usr/bin/env python3
"""Reject production dependencies that would outsource large multiplication."""

from __future__ import annotations

from pathlib import Path
import re
import sys

ROOT = Path(__file__).resolve().parents[1]
PRODUCTION_DIRS = [ROOT / "include", ROOT / "src", ROOT / "apps"]
FORBIDDEN = {
    r"boost[/\\]multiprecision": "Boost.Multiprecision",
    r"\bboost::multiprecision\b": "Boost.Multiprecision",
    r"[<\"]gmp\.h[>\"]": "GMP",
    r"\bmpz_[A-Za-z0-9_]*\b": "GMP mpz API",
    r"[<\"]mpir\.h[>\"]": "MPIR",
    r"[<\"]openssl/bn\.h[>\"]": "OpenSSL BIGNUM",
    r"[<\"]Python\.h[>\"]": "embedded Python bigint",
}


def main() -> int:
    violations: list[str] = []
    for directory in PRODUCTION_DIRS:
        for path in sorted(directory.rglob("*")):
            if path.suffix not in {".h", ".hpp", ".c", ".cc", ".cpp"}:
                continue
            text = path.read_text(encoding="utf-8")
            for pattern, label in FORBIDDEN.items():
                if re.search(pattern, text, flags=re.IGNORECASE):
                    violations.append(f"{path.relative_to(ROOT)}: forbidden {label}")
    if violations:
        print("\n".join(violations), file=sys.stderr)
        return 1
    print("production source policy: PASS")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
