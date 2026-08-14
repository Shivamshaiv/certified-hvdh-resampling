#!/usr/bin/env python3
"""Validate and display the machine-readable proof ledger."""

from __future__ import annotations

import argparse
import json
from pathlib import Path
import sys

ROOT = Path(__file__).resolve().parents[1]
LEDGER = ROOT / "proof" / "obligations.json"


def main() -> int:
    parser = argparse.ArgumentParser()
    parser.add_argument(
        "--require-complete",
        action="store_true",
        help="fail unless every blocker is complete in correctness and complexity",
    )
    args = parser.parse_args()

    data = json.loads(LEDGER.read_text(encoding="utf-8"))
    allowed = set(data["statuses"])
    obligations = data["obligations"]
    seen: set[str] = set()
    errors: list[str] = []

    print(f"Claim: {data['claim']}")
    print(f"Profile: {data['target_profile']}")
    print()
    print(f"{'ID':<10} {'correctness':<12} {'complexity':<12} {'blocker':<8} title")
    print("-" * 92)
    for item in obligations:
        identifier = item["id"]
        if identifier in seen:
            errors.append(f"duplicate obligation id: {identifier}")
        seen.add(identifier)
        for field in ("correctness", "complexity"):
            if item[field] not in allowed:
                errors.append(f"{identifier}: invalid {field} status {item[field]!r}")
        for relative_path in item.get("code", []):
            path = ROOT / relative_path
            if not path.is_file():
                errors.append(f"{identifier}: missing referenced file {relative_path}")
        print(
            f"{identifier:<10} {item['correctness']:<12} {item['complexity']:<12} "
            f"{str(item['blocker']):<8} {item['title']}"
        )

    blockers = [
        item
        for item in obligations
        if item["blocker"]
        and (item["correctness"] != "complete" or item["complexity"] != "complete")
    ]
    print()
    print(f"Open full-multiplier blockers: {len(blockers)}")

    if errors:
        for error in errors:
            print(f"ledger error: {error}", file=sys.stderr)
        return 2
    if args.require_complete and blockers:
        return 1
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
