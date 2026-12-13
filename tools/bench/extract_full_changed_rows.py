"""Extract the exact non-rotation rows for scientific replay of a full capture.

The rotation report must have been generated locally by check_rotation_capture
against the same two archived captures; the strict comparison stays intact.
"""
from __future__ import annotations

import argparse
from contextlib import chdir, contextmanager
import tempfile
import gzip
import json
from pathlib import Path

from bitdiff import SCALAR_POSITIONS
from common import KERNELS, SITE, configure, digest, dump, identity
from check_rotation_capture import verified_profile, profile_configuration, canonical_requests, stage_capture
from horizon_rotation import APIS
from collections import Counter


def replay_context(eph, data, mode, tier):
    configure(eph, mode, tier)
    ctx = eph.EphemerisContext(str(data), KERNELS[tier])
    ctx.set_topo(*SITE)
    return ctx


def replay_options(description):
    parser = argparse.ArgumentParser(description=description)
    for key in ("data", "capture", "wheel"):
        parser.add_argument("--" + key, type=Path, required=True)
    return parser


@contextmanager
def replay_inputs(args):
    """Authenticate and stage one same-build worker before importing its wheel."""
    def header(role):
        with gzip.open(args.capture / f"{role}.jsonl.gz", "rt") as stream:
            return json.loads(next(stream))

    baseline, candidate = header("baseline"), header("candidate")
    rows = json.loads((args.capture / "changed-calc.json").read_text())
    wheel = args.wheel.absolute()
    with tempfile.TemporaryDirectory(prefix="replay-") as tmp:
        data = Path(tmp)
        spec = stage_capture(baseline, candidate, args.data, data)
        with chdir(data):
            import libephemeris as eph
            build = identity(wheel)
            control = baseline if getattr(args, 'role', None) == 'baseline' else candidate
            if build['wheel'] != control['build']['wheel']:
                raise ValueError('installed replay wheel differs from capture')
            yield eph, data, spec.get('assist'), build, rows


def rotation_only(receipt):
    if (receipt.get('scope') != 'rotation' or 'native_node_rates' in receipt
            or 'stored_node_frames' in receipt):
        raise ValueError('a rotation-only receipt is required')


def changed_rows(left, right, spec, rotation):
    """Verify the actual request stream even when both captures agree."""
    coverage, changes = Counter(), Counter()
    for expected in canonical_requests(spec):
        a, b = next(left, None), next(right, None)
        if a is None or b is None:
            raise ValueError('incomplete corpus')
        x = json.loads(a)
        if not isinstance(x, list) or len(x) != 6 or dump(x[:5]) != dump(expected):
            raise ValueError('noncanonical request')
        case = f'{x[0]}/{x[1]}/{x[3]}'
        coverage[case] += 1
        if a != b:
            y = json.loads(b)
            if not isinstance(y, list) or len(y) != 6 or dump(y[:5]) != dump(expected):
                raise ValueError('mismatched request')
            if dump(x[5]) != dump(y[5]):
                changes[case] += 1
                yield x, y
    trailer = {'count': sum(coverage.values()), 'coverage': dict(coverage)}
    if (trailer['count'] != spec['expected_count'] or trailer['count'] != rotation['count']
            or dict(changes) != rotation['changes']):
        raise ValueError('inconsistent rotation totals')
    for stream in (left, right):
        if dump(json.loads(next(stream, 'null'))) != dump(trailer) or next(stream, None) is not None:
            raise ValueError('incomplete capture or bad trailer')


def extract(directory: Path) -> list:
    baseline = directory / "baseline.jsonl.gz"
    candidate = directory / "candidate.jsonl.gz"
    rotation = json.loads((directory / "rotation-qualification.json").read_text())
    rotation_only(rotation)
    for role, path in (("baseline", baseline), ("candidate", candidate)):
        if rotation[f"{role}_sha256"] != digest(path):
            raise ValueError(f"{role} capture does not match the rotation receipt")
    failures = {(row["case"], row["index"]) for row in rotation["failures"]}
    if len(failures) != len(rotation["failures"]):
        raise ValueError("duplicate rotation failure")
    rows = []
    seen = set()
    with gzip.open(baseline, "rt") as left, gzip.open(candidate, "rt") as right:
        a, b = json.loads(next(left)), json.loads(next(right))
        profile_configuration(a, b)
        spec = verified_profile(a)
        for old, new in changed_rows(left, right, spec, rotation):
            mode, tier, index, api, _ = old[:5]
            key = (f"{mode}/{tier}/{api}", index)
            if key not in failures:
                if api not in APIS:
                    raise ValueError('unaccounted non-rotation change')
                continue
            if api not in SCALAR_POSITIONS:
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
