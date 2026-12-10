"""Independent no-speed position grids for exact captured rate-only deltas."""

import argparse, gzip, json, math, os, sys, tempfile
from pathlib import Path
import numpy as np

p = argparse.ArgumentParser(description=__doc__)
p.add_argument("--bench", type=Path, required=True)
p.add_argument("--data", type=Path, required=True)
p.add_argument("--capture", type=Path, required=True)
p.add_argument("--kind", choices=("node", "assist"), required=True)
a = p.parse_args()
sys.path.insert(0, str(a.bench))
from common import configure, prepare, prepare_assist, SITE, KERNELS, dump
from check_rotation_capture import decode

with gzip.open(a.capture / "baseline.jsonl.gz", "rt") as f:
    spec = json.loads(next(f))["spec"]
rows = json.loads((a.capture / "changed-calc.json").read_text())
previous = json.loads((a.capture.parent / "routes-previous.json").read_text())["rows"]
with tempfile.TemporaryDirectory(prefix="rate-oracle-") as tmp:
    data = Path(tmp)
    actual = prepare(a.data, data, {m for m, _ in spec["matrix"]}, {t for _, t in spec["matrix"]}, companions=True)
    norm = lambda x: {k: {n: v for n, v in value.items() if n != "path"} for k, value in x.items()}
    assert dump(norm(actual)) == dump(norm(spec["data"]))
    assist = prepare_assist(a.data, data, spec.get('assist'))
    for k in list(os.environ):
        if k.startswith("LIBEPHEMERIS_") or k == 'ASSIST_DIR':
            del os.environ[k]
    os.environ['ASSIST_DIR'] = str(data / 'assist')
    os.environ.update(LIBEPHEMERIS_DATA_DIR=str(data), LIBEPHEMERIS_CONFIG=str(data / "absent.toml"), LIBEPHEMERIS_ENV_FILE=str(data / "absent.env"))
    import libephemeris as e

    out = []
    config = None
    for (left, right), prior in zip(rows, previous, strict=True):
        assert left[:5] == right[:5] == prior["request"], "receipt request mismatch"
        mode, tier, index, api, params, old = left
        tt, body, flags = decode(params)
        if a.kind == "node" and body != 11:
            continue
        if a.kind == "assist" and (body == 11 or prior["equal_candidate"]):
            continue
        if config != (mode, tier):
            configure(e, mode, tier)
            ctx = e.EphemerisContext(str(data), KERNELS[tier])
            ctx.set_topo(*SITE)
            config = (mode, tier)
        fn = getattr(ctx, api.removeprefix("context.")) if api.startswith("context.") else getattr(e, api)
        source = "Skyfield" if a.kind == "node" else "ASSIST"
        f = flags & ~(e.FLG_SPEED | e.FLG_SPEED3)
        candidate, returned = decode(right[-1]["value"])
        control, control_returned = decode(old["value"] if a.kind == "node" else prior["result"]["value"])
        assert returned == control_returned and candidate[:3] == control[:3]
        assert right[-1]["warnings"] == (old["warnings"] if a.kind == "node" else prior["result"]["warnings"])

        def sample(t):
            token = e.start_tracing()
            try:
                x, ret = fn(t, body, f)
                trace = e.get_trace_results()
                assert trace.get(body) == source, (body, t, trace)
                assert all(map(math.isfinite, x))
                return np.array(x[:3]), ret
            finally:
                token.reset()

        central, rf = sample(tt)

        # For UT calls, physical rates are per TT day. Use the independent
        # native TimeScale map (original date / offset pair) to measure the
        # derivative's time-scale factor at the same sample offsets.
        def time_offset(t):
            if not api.endswith("_ut"):
                return t - tt
            ts = ctx.get_timescale() if api.startswith("context.") else e.get_timescale()
            u, d = ts.ut1_jd(t)
            u0, d0 = ts.ut1_jd(tt)
            return (u - u0) + (d - d0)

        xyz = bool(returned & e.FLG_XYZ)
        rad = bool(returned & e.FLG_RADIANS) and not xyz
        period = 2 * math.pi if rad else 360.0

        def delta(x):
            d = x - central
            if not xyz:
                d[0] = math.remainder(d[0], period)
            return d

        references = []
        for h in (1 / 256, 1 / 512, 1 / 1024, 1 / 2048):
            xs = np.array([time_offset(tt + j * h) / h for j in (-2, -1, 0, 1, 2)])
            rhs = np.zeros(5)
            rhs[1] = 1
            w = np.linalg.solve(np.vander(xs, 5, increasing=True).T, rhs)
            points = np.array([delta(sample(tt + j * h)[0]) for j in (-2, -1, 0, 1, 2)])
            rate = np.einsum("i,ij->j", w, points) / h
            references.append(dict(h=h, rate=rate.tolist(), residual=(np.array(candidate[3:]) - rate).tolist()))
        out.append(dict(request=left[:5], flags=returned, source=source, center_error=(central - np.array(candidate[:3])).tolist(), candidate=candidate, control=control, references=references))
    print(json.dumps(dict(kind=a.kind, count=len(out), assist=assist, rows=out), allow_nan=False))
