"""Negative controls for exact changed-row extraction."""
import gzip
import hashlib
import json
import sys
from pathlib import Path

import pytest

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "bench"))
from extract_full_changed_rows import extract


def fixture(directory: Path, *, duplicate=False, api="calc", unmatched=False):
    old = ["skyfield", "base", 1, api, {"tuple": [1, 11, 256]}, {"value": 1}]
    new = [*old[:5], {"value": 2}]
    hashes = {}
    for role, row in (("baseline", old), ("candidate", new)):
        path = directory / f"{role}.jsonl.gz"
        with gzip.open(path, "wt") as stream:
            stream.write(json.dumps({"header": role}) + "\n")
            for _ in range(2 if duplicate else 1):
                stream.write(json.dumps(row) + "\n")
        hashes[f"{role}_sha256"] = hashlib.sha256(path.read_bytes()).hexdigest()
    (directory / "rotation-qualification.json").write_text(
        json.dumps({**hashes, "failures": [{"case": f"skyfield/base/{api}", "index": 2 if unmatched else 1}]})
    )
    return old, new


def test_extract_exact_row(tmp_path):
    old, new = fixture(tmp_path)
    assert extract(tmp_path) == [(old, new)]


@pytest.mark.parametrize("kwargs", [{"duplicate": True}, {"api": "houses"}, {"unmatched": True}])
def test_extract_rejects_unqualified_rows(tmp_path, kwargs):
    fixture(tmp_path, **kwargs)
    with pytest.raises(ValueError):
        extract(tmp_path)


def test_extract_rejects_capture_drift(tmp_path):
    fixture(tmp_path)
    with (tmp_path / "candidate.jsonl.gz").open("ab") as stream:
        stream.write(b"corrupt")
    with pytest.raises(ValueError, match="does not match"):
        extract(tmp_path)
