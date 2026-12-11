"""Model-relative independent correction of exact ASSIST corpus geometries.

Use the numerical source's unbent finite-emission ray as a shared anchor;
no corrected apparent position or returned velocity enters PPN/aberration.
Origin geometry is checked separately through geometric source calls.
"""

import argparse, gzip, json, math, os, sys, tempfile
from pathlib import Path
import numpy as np, erfa
from jplephem.spk import SPK

p = argparse.ArgumentParser(description=__doc__)
p.add_argument("--bench", type=Path, required=True)
p.add_argument("--data", type=Path, required=True)
p.add_argument("--capture", type=Path, required=True)
p.add_argument("--wheel", type=Path, required=True)
controls = p.add_mutually_exclusive_group()
controls.add_argument('--write-unbent-control', type=Path, help='capture anchors on an authenticated pre-Earth-NOGDEFL wheel')
controls.add_argument('--unbent-control', type=Path, help='use the pre-change unbent anchors for topocentric corrections')
a = p.parse_args()
sys.path.insert(0, str(a.bench))
from common import configure, prepare, prepare_assist, SITE, KERNELS, dump, identity, digest
from check_rotation_capture import decode
from node_tier_reference_trial import clock
from check_fast_arc_projection import norm, deflector_state, PPN, AU, C

with gzip.open(a.capture / "baseline.jsonl.gz", "rt") as f:
    spec = json.loads(next(f))["spec"]
with gzip.open(a.capture / 'candidate.jsonl.gz', 'rt') as f:
    candidate_header = json.loads(next(f))
rows = json.loads((a.capture / "changed-calc.json").read_text())
control = json.loads(a.unbent_control.read_text()) if a.unbent_control else None
control_rows = {} if control is None else {dump(r['request']): r for r in control['rows']}
if control is not None and (control['spec'] != spec or len(control_rows) != len(control['rows'])):
    raise ValueError('invalid unbent control request/input identity')


def earth_bend(ray, site):
    """Independent Earth-surface term on the declared central limb branch."""
    rad = norm(ray)
    p = ray / rad
    emag = norm(site)
    eh = site / emag
    qh = (ray + site) / norm(ray + site)
    edotp = np.dot(eh, p)
    limb = math.asin(min(1., 6378136.6 / AU / emag))
    if (math.pi-math.acos(np.clip(edotp, -1, 1))) / limb >= .8 and abs(edotp) <= .99999999999 and 1 + np.dot(qh, eh) > 0:
        return ray + rad * PPN / 332946.050895 / emag / (1 + np.dot(qh, eh)) * (np.dot(p, qh) * eh - edotp * qh)
    return ray
with tempfile.TemporaryDirectory(prefix="assist-pos-oracle-") as tmp:
    data = Path(tmp)
    actual = prepare(a.data, data, {m for m, _ in spec["matrix"]}, {t for _, t in spec["matrix"]}, companions=True)
    normal = lambda x: {k: {n: v for n, v in value.items() if n != "path"} for k, value in x.items()}
    assert dump(normal(actual)) == dump(normal(spec["data"]))
    assist = prepare_assist(a.data, data, spec.get('assist'))
    if control is not None and control.get('assist') != assist:
        raise ValueError('unbent control force inputs differ')
    from common import clear_engine_environment
    clear_engine_environment()
    os.environ['ASSIST_DIR'] = str(data / 'assist')
    os.environ.update(LIBEPHEMERIS_DATA_DIR=str(data), LIBEPHEMERIS_CONFIG=str(data / "absent.toml"), LIBEPHEMERIS_ENV_FILE=str(data / "absent.env"))
    import libephemeris as e
    build = identity(a.wheel)
    if not a.write_unbent_control and build['wheel']['sha256'] != candidate_header['build']['wheel']['sha256']:
        raise ValueError('replayed candidate archive differs from capture')
    if control is not None and control['build']['wheel']['sha256'] == build['wheel']['sha256']:
        raise ValueError('unbent control must be a separate pre-change wheel')

    cfg = None
    out = []
    cache = {}
    kernel = None
    for left, right in rows:
        mode, tier, index, api, params, prior = left
        epoch, body, flags = decode(params)
        if body == 11:
            continue
        if cfg != (mode, tier):
            if kernel:
                kernel.close()
            configure(e, mode, tier)
            ctx = e.EphemerisContext(str(data), KERNELS[tier])
            ctx.set_topo(*SITE)
            kernel = SPK.open(data / KERNELS[tier])
            cfg = (mode, tier)
        isctx = api.startswith("context.")
        isut = api.endswith("_ut")
        fn = getattr(ctx, api.removeprefix("context.")) if isctx else getattr(e, api)
        calc_tt = ctx.calc if isctx else e.calc

        def call(t, f, func=fn):
            token = e.start_tracing()
            try:
                x, r = func(t, body, f)
                assert e.get_trace_results().get(body) == "ASSIST"
                return np.array(x), r
            finally:
                token.reset()

        ts = ctx.get_timescale() if isctx else e.get_timescale()
        tt = sum(ts.ut1_jd(epoch)) if isut else epoch
        # Derive UT from the same declared clock mapping for independent site input.
        ut = epoch if isut else tt - e.deltat(tt)
        candidate, returned = decode(right[-1]["value"])
        candidate = np.array(candidate)
        F = e.FLG_J2000 | e.FLG_EQUATORIAL | e.FLG_XYZ | e.FLG_NOABERR | e.FLG_NOGDEFL
        center = returned & (e.FLG_TOPOCTR | e.FLG_BARYCTR | e.FLG_HELCTR)
        plain_flags = flags & ~(e.FLG_SPEED | e.FLG_SPEED3)
        topo = bool(center & e.FLG_TOPOCTR)
        if a.write_unbent_control:
            if topo:
                raw, _ = call(epoch, F | center)
                anchor, _ = call(epoch, plain_flags | e.FLG_NOABERR | e.FLG_NOGDEFL)
                out.append(dict(request=left[:5], geo=raw[:3].tolist(), anchor=anchor[:3].tolist()))
            continue
        current, ret = call(epoch, flags)
        assert tuple(current) == tuple(candidate) and ret == returned
        if topo and dump(left[:5]) not in control_rows:
            raise ValueError('topocentric qualification needs the exact pre-change unbent control row')
        ctl = control_rows.get(dump(left[:5]))
        key = (mode, tier, api, epoch, body, center)
        if key not in cache:
            if topo:
                geo = np.array(ctl['geo'])
            else:
                raw, _ = call(epoch, F | center)
                geo = raw[:3]
            w = math.floor(tt)
            fr = tt - w
            correction, _ = clock(np.array([w]), np.array([fr]))
            tdb = fr + float(correction[0])
            earth = (kernel[0, 3].compute(w, tdb) + kernel[3, 399].compute(w, tdb)) * 1000 / AU
            v = (kernel[0, 3].compute_and_differentiate(w, tdb)[1] + kernel[3, 399].compute_and_differentiate(w, tdb)[1]) * 1000 / AU
            site = np.zeros(3)
            site_velocity = np.zeros(3)
            site_error = None
            if center & e.FLG_TOPOCTR:
                lon, lat, alt = SITE
                itrs = erfa.gd2gc(1, math.radians(lon), math.radians(lat), alt)
                rotation = erfa.c2t06a(w, fr, math.floor(ut), ut % 1, 0.0, 0.0).T
                site = rotation @ itrs / AU
                site_velocity = rotation @ np.cross(np.array([0.0, 0.0, 7.292115e-5 * 86400]), itrs) / AU
                a0, _ = call(epoch, F | e.FLG_TRUEPOS)
                a1, _ = call(epoch, F | e.FLG_TRUEPOS | e.FLG_TOPOCTR)
                site_error = norm((a0[:3] - a1[:3]) - site) * AU
            observer = earth + site
            radius = norm(geo)
            delay = radius / C
            apparent = geo.copy()
            origin_error = None
            if not center & (e.FLG_BARYCTR | e.FLG_HELCTR):
                for target, rmass in ((10, 1.0), (5, 1047.3486), (6, 3497.898)):
                    q = apparent / radius
                    close = np.clip(np.dot(q, deflector_state(kernel, target, tt, 0.0) - observer) / C, 0.0, delay)
                    pe = observer - deflector_state(kernel, target, tt, -float(close))
                    pq = apparent + pe
                    emag = norm(pe)
                    qmag = norm(pq)
                    if qmag == 0 or emag < 0.01:
                        continue
                    eh = pe / emag
                    qh = pq / qmag
                    edotp = np.dot(eh, q)
                    if abs(edotp) > 0.99999999999:
                        continue
                    apparent += radius * PPN / rmass / emag / max(1 + np.dot(qh, eh), 1e-6 / max(1.0, emag**2)) * (np.dot(q, qh) * eh - edotp * qh)
                if topo:
                    apparent = earth_bend(apparent, site)
            if center & e.FLG_BARYCTR:
                # Independently iterate the emission target using geometric source calls.
                x, _ = call(tt, F | center | e.FLG_TRUEPOS, calc_tt)
                pred = x[:3]
                for _ in range(2):
                    x, _ = call(tt - norm(pred) / C, F | center | e.FLG_TRUEPOS, calc_tt)
                    pred = x[:3]
                origin_error = norm(pred - geo) * AU / 1000
            earth_only = earth_bend(geo, site) if topo else geo.copy()
            cache[key] = (geo, apparent, earth_only, v + site_velocity, site_error, origin_error)
        geo, bent, earth_only, velocity, site_error, origin_error = cache[key]
        corrected = earth_only.copy() if returned & e.FLG_NOGDEFL else bent.copy()
        if not returned & e.FLG_NOABERR and not center & (e.FLG_BARYCTR | e.FLG_HELCTR):
            radius = norm(corrected)
            unit = corrected / radius
            beta = velocity / C
            u = unit + beta - np.dot(unit, beta) * unit
            corrected = u / norm(u) * radius
        # Compare the independent vector correction in the requested public frame,
        # anchored by the corresponding uncorrected public ray. Sidereal offsets
        # cancel; the frame rotation is evaluated independently from the poles.
        if topo:
            anchor = np.array(ctl['anchor'])
        else:
            anchor, _ = call(epoch, plain_flags | e.FLG_NOABERR | e.FLG_NOGDEFL)
        w = math.floor(tt)
        fr = tt - w
        year = 2000 + (tt - 2451545.0) / 365.25
        eq = erfa.ltp(year)
        eps = math.acos(np.clip(np.dot(erfa.ltpecl(year), erfa.ltpequ(year)), -1, 1))
        psi, deps = erfa.nut06a(w, fr)
        if returned & e.FLG_J2000:
            transform = np.eye(3) if returned & e.FLG_EQUATORIAL else erfa.rx(84381.406 / 3600 * math.pi / 180, np.eye(3))
        else:
            transform = erfa.rx(eps, eq)
            if not returned & (e.FLG_NONUT | e.FLG_SIDEREAL):
                transform = erfa.rz(-psi, transform)
            if returned & e.FLG_EQUATORIAL:
                transform = erfa.rx(-(eps + (0 if returned & (e.FLG_NONUT | e.FLG_SIDEREAL) else deps)), transform)

        def sph(v):
            return np.array([math.atan2(v[1], v[0]), math.atan2(v[2], math.hypot(v[0], v[1])), norm(v)])

        p0 = transform @ geo
        p1 = transform @ corrected
        if returned & e.FLG_XYZ:
            # No corpus XYZ case requests a sidereal mode.
            expected = anchor[:3] + p1 - p0
            err = norm(candidate[:3] - expected) * AU / 1000
            metric = "vector_km"
        else:
            delta = sph(p1) - sph(p0)
            delta[0] = math.remainder(delta[0], 2 * math.pi)
            if not returned & e.FLG_RADIANS:
                delta[:2] *= 180 / math.pi
            expected = anchor[:3] + delta
            res = candidate[:3] - expected
            res[0] = math.remainder(res[0], 2 * math.pi if returned & e.FLG_RADIANS else 360.0)
            err = norm(res[:2]) * (206264.806247 if returned & e.FLG_RADIANS else 3600)
            metric = "angle_arcsec"
        out.append(
            dict(
                request=left[:5],
                metric=metric,
                residual=err,
                site_error_m=site_error,
                barycentric_origin_error_km=origin_error,
                expected=expected.tolist(),
                actual=candidate[:3].tolist(),
                radius_error_au=float(abs(candidate[2] - expected[2])) if metric == "angle_arcsec" else None,
            )
        )
    if a.write_unbent_control:
        with a.write_unbent_control.open('x', encoding='utf-8') as stream:
            json.dump(dict(build=build, spec=spec, assist=assist, rows=out), stream, allow_nan=False)
    else:
        print(json.dumps(dict(count=len(out), assist=assist, build=build,
                              unbent_control_sha256=digest(a.unbent_control) if a.unbent_control else None,
                              rows=out), allow_nan=False))
    if kernel:
        kernel.close()
