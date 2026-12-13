"""Negative controls for exact changed-row extraction."""
import gzip
import hashlib
import json
import sys
from pathlib import Path

import pytest

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "bench"))
from extract_full_changed_rows import extract
from qualify_full_receipts import partition, qualify


@pytest.fixture(autouse=True)
def single_request(monkeypatch):
    import extract_full_changed_rows as replay
    monkeypatch.setattr(replay, 'profile_configuration', lambda a, b: None)
    monkeypatch.setattr(replay, 'verified_profile', lambda h: h)
    monkeypatch.setattr(replay, 'canonical_requests', lambda h: [h['request']])


def fixture(directory: Path, *, duplicate=False, api="calc", unmatched=False):
    old = ["skyfield", "base", 1, api, {"tuple": [1, 11, 256]}, {"value": 1}]
    new = [*old[:5], {"value": 2}]
    hashes = {}
    for role, row in (("baseline", old), ("candidate", new)):
        path = directory / f"{role}.jsonl.gz"
        with gzip.open(path, "wt") as stream:
            stream.write(json.dumps({"request": old[:5], "expected_count": 1}) + "\n")
            for _ in range(2 if duplicate else 1):
                stream.write(json.dumps(row) + "\n")
            changes = {f"skyfield/base/{api}": 1}
            stream.write(json.dumps({"count": 1, "coverage": changes}) + "\n")
        hashes[f"{role}_sha256"] = hashlib.sha256(path.read_bytes()).hexdigest()
    (directory / "rotation-qualification.json").write_text(
        json.dumps({**hashes, "scope": "rotation", "count": 1, "changes": changes, "failures": [{"case": f"skyfield/base/{api}", "index": 2 if unmatched else 1}]})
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


def test_wrong_receipt_scope_or_missing_node_is_rejected(tmp_path):
    fixture(tmp_path)
    path = tmp_path / 'rotation-qualification.json'
    strict = json.loads(path.read_text())
    row, = strict['failures']
    row['message'] = 'unexpected result change'
    combined = dict(strict, scope='native+stored', native_node_rates=[row], stored_node_frames=[], failures=[])
    partition(combined, strict)
    path.write_text(json.dumps(combined))
    with pytest.raises(ValueError, match='rotation-only'):
        extract(tmp_path)
    with pytest.raises(ValueError, match='rotation-only'):
        partition(combined, combined)
    for mutation in (dict(native_node_rates=[]), dict(stored_node_frames=[row])):
        with pytest.raises(ValueError, match='attribution'):
            partition(dict(combined, **mutation), strict)


def test_full_receipts_reject_short_or_substituted_capture(tmp_path):
    fixture(tmp_path)
    strict = json.loads((tmp_path / 'rotation-qualification.json').read_text())
    combined = tmp_path / 'all-node-qualification.json'
    combined.write_text(json.dumps(strict))
    with pytest.raises(ValueError, match='incomplete full capture'):
        qualify(tmp_path, tmp_path, tmp_path)
    combined.write_text(json.dumps(dict(strict, candidate_sha256=strict['baseline_sha256'])))
    with pytest.raises(ValueError, match='candidate capture digest mismatch'):
        qualify(tmp_path, tmp_path, tmp_path)
