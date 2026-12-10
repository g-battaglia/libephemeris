"""Predict the native stencil delta through the existing output map.

This is a differential check against the old public no-speed geometric
positions, not a claim that the historical moving-frame map is exact.
"""

import argparse, gzip, json, math, os, sys, tempfile
from pathlib import Path
import numpy as np, erfa

p = argparse.ArgumentParser(description=__doc__)
p.add_argument("--bench", type=Path, required=True)
p.add_argument("--data", type=Path, required=True)
p.add_argument("--capture", type=Path, required=True)
a = p.parse_args()
sys.path.insert(0, str(a.bench))
from common import configure, prepare, SITE, KERNELS, dump
from check_rotation_capture import decode

with gzip.open(a.capture / "baseline.jsonl.gz", "rt") as f:
    spec = json.loads(next(f))["spec"]
rows = json.loads((a.capture / "changed-calc.json").read_text())
D = math.pi / 180


def unit(lon, lat):
    l, b = lon * D, lat * D
    return np.array([math.cos(b) * math.cos(l), math.cos(b) * math.sin(l), math.sin(b)])


def angles(v):
    return np.array([math.degrees(math.atan2(v[1], v[0])) % 360, math.degrees(math.atan2(v[2], math.hypot(v[0], v[1])))])


def eps(t):
    year = 2000 + (t - 2451545.0) / 365.25
    return math.acos(np.clip(np.dot(erfa.ltpecl(year), erfa.ltpequ(year)), -1, 1))


def precess(lon, lat, t):
    year = 2000 + (t - 2451545.0) / 365.25
    frame = erfa.rx(eps(2451545.0), erfa.ltp(2000.0) @ erfa.ltp(year).T @ erfa.rx(-eps(t), np.eye(3)))
    return angles(frame @ unit(lon, lat))


def velocity_basis(lon, lat, radius, rate):
    l, b = lon * D, lat * D
    u = unit(lon, lat)
    east = np.array([-math.sin(l), math.cos(l), 0.0])
    north = np.array([-math.sin(b) * math.cos(l), -math.sin(b) * math.sin(l), math.cos(b)])
    return radius * math.cos(b) * rate[0] * D * east + radius * rate[1] * D * north + rate[2] * u


def angular_difference(a, b):
    return math.remainder(a - b, 360.0)


with tempfile.TemporaryDirectory(prefix="native-node-frame-delta-") as tmp:
    data = Path(tmp)
    actual = prepare(a.data, data, {m for m, _ in spec["matrix"]}, {t for _, t in spec["matrix"]}, companions=True)
    normalize = lambda x: {k: {n: v for n, v in value.items() if n != "path"} for k, value in x.items()}
    assert dump(normalize(actual)) == dump(normalize(spec["data"]))
    for k in list(os.environ):
        if k.startswith("LIBEPHEMERIS_"):
            del os.environ[k]
    os.environ.update(LIBEPHEMERIS_DATA_DIR=str(data), LIBEPHEMERIS_CONFIG=str(data / "absent.toml"), LIBEPHEMERIS_ENV_FILE=str(data / "absent.env"))
    import libephemeris as e

    cfg = None
    result = []
    for old, new in rows:
        mode, tier, index, api, params, before = old
        epoch, body, flags = decode(params)
        if body != 11:
            continue
        if cfg != (mode, tier):
            configure(e, mode, tier)
            ctx = e.EphemerisContext(str(data), KERNELS[tier])
            ctx.set_topo(*SITE)
            cfg = (mode, tier)
        c, s = decode(new[-1]["value"])
        b, f = decode(before["value"])
        assert c[:3] == b[:3] and s == f
        isctx = api.startswith("context.")
        isut = api.endswith("_ut")
        source = ctx if isctx else e
        tt = sum(source.get_timescale().ut1_jd(epoch)) if isut else epoch
        nonut = bool(s & (e.FLG_NONUT | e.FLG_J2000)) or (s & e.FLG_EQUATORIAL != 0 and s & e.FLG_SIDEREAL != 0)
        raw_flags = s & ~(e.FLG_SPEED | e.FLG_SPEED3 | e.FLG_XYZ | e.FLG_RADIANS | e.FLG_J2000 | e.FLG_EQUATORIAL | e.FLG_SIDEREAL | e.FLG_NONUT)
        if nonut:
            raw_flags |= e.FLG_NONUT

        def sample(t):
            token = e.start_tracing()
            try:
                x, r = source.calc(t, body, raw_flags)
                assert e.get_trace_results().get(11) == "Skyfield"
                return np.array(x[:3])
            finally:
                token.reset()

        center = sample(tt)
        radius = center[2]
        predictions = []
        for h in (0.05, 1 / 4096):
            x, y = sample(tt - h), sample(tt + h)
            delta = y - x
            delta[0] = angular_difference(y[0], x[0])
            rate = delta / (2 * h)
            pos = center.copy()
            if s & e.FLG_J2000:
                lo = precess(pos[0] - rate[0] * 0.5, pos[1] - rate[1] * 0.5, tt - 0.5)
                hi = precess(pos[0] + rate[0] * 0.5, pos[1] + rate[1] * 0.5, tt + 0.5)
                rate[:2] = [angular_difference(hi[0], lo[0]), hi[1] - lo[1]]
                pos[:2] = precess(pos[0], pos[1], tt)
            if s & e.FLG_EQUATORIAL:
                obliq = 84381.406 / 3600 * D if s & e.FLG_J2000 else eps(tt) + (0.0 if s & (e.FLG_NONUT | e.FLG_SIDEREAL) else erfa.nut06a(math.floor(tt), tt % 1)[1])
                R = erfa.rx(-obliq, np.eye(3))
                q = R @ unit(*pos[:2])
                v = R @ velocity_basis(*pos, rate)
                lon, lat = angles(q)
                u = unit(lon, lat)
                l, beta = lon * D, lat * D
                east = np.array([-math.sin(l), math.cos(l), 0.0])
                north = np.array([-math.sin(beta) * math.cos(l), -math.sin(beta) * math.sin(l), math.cos(beta)])
                rate[:2] = [np.dot(v, east) / (radius * math.cos(beta) * D), np.dot(v, north) / (radius * D)]
            predictions.append(rate)
        delta = predictions[1] - predictions[0]
        observed = np.array(c[3:]) - np.array(b[3:])
        if s & e.FLG_XYZ:
            central = np.array(c[:3])
            lon, lat = angles(central)
            r = math.hypot(*central)
            delta = velocity_basis(lon, lat, r, delta)
            units = "AU/day"
            res = (delta - observed).tolist()
        elif s & e.FLG_RADIANS:
            delta[:2] *= D
            units = "rad/day"
            res = (delta - observed).tolist()
        else:
            units = "deg/day"
            res = (delta - observed).tolist()
        result.append(dict(request=old[:5], units=units, flags=s, reference_delta=delta.tolist(), observed_delta=observed.tolist(), residual=res))
    print(json.dumps(dict(count=len(result), rows=result), allow_nan=False))
