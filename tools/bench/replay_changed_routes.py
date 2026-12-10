"""Exact changed-row reproduction and actual serving-route attribution.

This does not independently qualify the numerical value; it diagnoses the
scope and compares the previous integrated wheel without resetting the baseline.
"""

import argparse
import gzip
import json
import os
from pathlib import Path
import sys
import tempfile

p = argparse.ArgumentParser(description=__doc__)
p.add_argument("--bench", type=Path, required=True)
p.add_argument("--data", type=Path, required=True)
p.add_argument("--capture", type=Path, required=True)
p.add_argument("--wheel", type=Path, required=True)
p.add_argument("--role", choices=("baseline", "previous", "candidate"), required=True)
a = p.parse_args()
sys.path.insert(0, str(a.bench))
from bitdiff import outcome
from check_rotation_capture import decode
from common import SITE, KERNELS, configure, prepare, prepare_assist, identity, dump

with gzip.open(a.capture / "baseline.jsonl.gz", "rt") as f:
    left = json.loads(next(f))
with gzip.open(a.capture / "candidate.jsonl.gz", "rt") as f:
    right = json.loads(next(f))
if dump(left["spec"]) != dump(right["spec"]):
    raise ValueError("incompatible capture specs")
spec = left["spec"]
rows = json.loads((a.capture / "changed-calc.json").read_text())
with tempfile.TemporaryDirectory(prefix="changed-route-replay-") as tmp:
    data = Path(tmp)
    actual = prepare(a.data, data, {m for m, _ in spec["matrix"]}, {t for _, t in spec["matrix"]}, companions=True)
    normalize = lambda x: {k: {n: v for n, v in value.items() if n != "path"} for k, value in x.items()}
    if dump(normalize(actual)) != dump(normalize(spec["data"])):
        raise ValueError("inventory differs")
    assist = prepare_assist(a.data, data, spec.get('assist'))
    for k in list(os.environ):
        if k.startswith("LIBEPHEMERIS_") or k == 'ASSIST_DIR':
            del os.environ[k]
    os.environ['ASSIST_DIR'] = str(data / 'assist')
    os.environ.update(LIBEPHEMERIS_DATA_DIR=str(data), LIBEPHEMERIS_CONFIG=str(data / "absent.toml"), LIBEPHEMERIS_ENV_FILE=str(data / "absent.env"))
    import libephemeris as e

    build = identity(a.wheel)
    out = []
    configuration = None
    for old, new in rows:
        assert dump(old[:5]) == dump(new[:5])
        mode, tier, index, api, params, prior = old
        args = decode(params)
        if configuration != (mode, tier):
            configure(e, mode, tier)
            ctx = e.EphemerisContext(str(data), KERNELS[tier])
            ctx.set_topo(*SITE)
            configuration = (mode, tier)
        fn = getattr(ctx, api.removeprefix("context.")) if api.startswith("context.") else getattr(e, api)
        tok = e.start_tracing()
        try:
            got = outcome(fn, args)
            trace = e.get_trace_results()
        finally:
            tok.reset()
        out.append(dict(request=old[:5], trace=trace, result=got, equal_published=dump(got) == dump(prior), equal_candidate=dump(got) == dump(new[-1])))
    print(json.dumps(dict(role=a.role, build=build, assist=assist, rows=out), allow_nan=False))
