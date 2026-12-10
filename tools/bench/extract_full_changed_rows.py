"""Extract the exact non-rotation rows for scientific replay of a full capture.

The rotation report must have been generated locally by check_rotation_capture
against the same two archived captures; the strict comparison stays intact.
"""
from __future__ import annotations

import argparse
import gzip
import json
from pathlib import Path

from common import digest


def extract(directory: Path) -> list:
    baseline = directory / "baseline.jsonl.gz"
    candidate = directory / "candidate.jsonl.gz"
    rotation = json.loads((directory / "rotation-qualification.json").read_text())
    for role, path in (("baseline", baseline), ("candidate", candidate)):
        if rotation[f"{role}_sha256"] != digest(path):
            raise ValueError(f"{role} capture does not match the rotation receipt")
    failures = {(row["case"], row["index"]) for row in rotation["failures"]}
    if len(failures) != len(rotation["failures"]):
        raise ValueError("duplicate rotation failure")
    rows = []
    seen = set()
    with gzip.open(baseline, "rt") as left, gzip.open(candidate, "rt") as right:
        for a, b in zip(left, right, strict=True):
            if a == b:
                continue
            old, new = map(json.loads, (a, b))
            if isinstance(old, dict) and isinstance(new, dict):
                continue  # Metadata/trailer checked in the full canonical replay.
            if old[:5] != new[:5]:
                raise ValueError("mismatched request")
            mode, tier, index, api, _ = old[:5]
            key = (f"{mode}/{tier}/{api}", index)
            if key not in failures:
                continue
            if api not in {"calc", "calc_ut", "context.calc", "context.calc_ut"}:
                raise ValueError(f"unexpected changed API: {api}")
            if key in seen:
                raise ValueError("duplicate changed request")
            rows.append((old, new))
            seen.add(key)
    if seen != failures:
        raise ValueError("not every rotation failure has a changed calc row")
    return rows


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("directory", type=Path)
    args = parser.parse_args()
    rows = extract(args.directory)
    with (args.directory / "changed-calc.json").open("x", encoding="utf-8") as stream:
        json.dump(rows, stream, allow_nan=False)
    print(f"Extracted {len(rows)} exact non-rotation changes")


if __name__ == "__main__":
    main()
