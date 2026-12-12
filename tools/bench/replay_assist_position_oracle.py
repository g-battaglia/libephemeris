"""Model-relative independent correction of exact ASSIST corpus geometries.

Check N16 targets against the published kernel in TDB. For integrated
targets use the model's geometric barycentric orbit. Independently reconstruct
the observer, light time, deflection, aberration and frame correction.
"""

import json
import math

import numpy as np
import erfa
from jplephem.spk import SPK

from common import configure, SITE, KERNELS
from check_rotation_capture import decode
from extract_full_changed_rows import replay_inputs, replay_options
from node_tier_reference_trial import clock
from check_fast_arc_projection import bend, norm, site_state, deflector_state, AU, C

from check_pallas_projection import tdb_parts


def emission_ray(target, observer, truepos):
    ray = target(0.) - observer
    if not truepos:
        for _ in range(2):
            ray = target(-norm(ray)/C) - observer
    return ray


with replay_inputs(replay_options(__doc__).parse_args()) as (e, data, assist, build, rows):
    n16 = SPK.open(data / 'assist/sb441-n16.bsp')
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
        truepos = bool(returned & e.FLG_TRUEPOS)
        current, ret = call(epoch, flags)
        assert tuple(current) == tuple(candidate) and ret == returned
        key = (mode, tier, api, epoch, body, center, truepos)
        if key not in cache:
            raw, _ = call(epoch, F | center | (returned & e.FLG_TRUEPOS))
            raw = raw[:3]
            w = math.floor(tt)
            fr = tt - w
            correction, _ = clock(np.array([w]), np.array([fr]))
            tdb = fr + float(correction[0])
            earth = (kernel[0, 3].compute(w, tdb) + kernel[3, 399].compute(w, tdb)) * 1000 / AU
            v = (kernel[0, 3].compute_and_differentiate(w, tdb)[1] + kernel[3, 399].compute_and_differentiate(w, tdb)[1]) * 1000 / AU
            site = np.zeros(3)
            site_velocity = np.zeros(3)
            site_error = None
            if topo:
                site, site_velocity = site_state(SITE, tt, ut)
                a0, _ = call(epoch, F | e.FLG_TRUEPOS)
                a1, _ = call(epoch, F | e.FLG_TRUEPOS | e.FLG_TOPOCTR)
                site_error = norm((a0[:3] - a1[:3]) - site) * AU
                assert site_error < 5.
            observer = earth + site
            if center & e.FLG_BARYCTR:
                observer = np.zeros(3)
            elif center & e.FLG_HELCTR:
                observer = deflector_state(kernel, 10, tt, 0.)
            number = 1 if body == 10001 else body-16
            def target(dt):
                if number in range(1, 5):
                    parts = tdb_parts(tt, dt)
                    segment = next(s for s in reversed(n16.segments)
                                   if s.center == 10 and s.target == 2000000+number
                                   and s.start_jd <= sum(parts) <= s.end_jd)
                    p = segment.compute(*parts)
                    return p*1000/AU + deflector_state(kernel, 10, tt, dt)
                return call(tt+dt, F | e.FLG_TRUEPOS | e.FLG_BARYCTR, calc_tt)[0][:3]
            predicted = emission_ray(target, observer, truepos)
            # The NOGDEFL topocentric anchor includes the Earth's surface term.
            geo = raw.copy()
            if topo and not truepos:
                for _ in range(2):
                    geo = raw + geo - bend(kernel, geo, observer, site, tt, 0., [None], {}, planets=False)
            origin_error = norm(predicted - geo)*AU/1000
            limit = .005 if topo else .0001 if number in range(1,5) else .3
            if origin_error >= limit:
                raise ValueError(f'origin mismatch: {key} {origin_error} km')
            if truepos or center & (e.FLG_BARYCTR | e.FLG_HELCTR):
                bent = raw
            else:
                bent = bend(kernel, geo, observer, site if topo else None, tt, 0., [None], {})
            cache[key] = raw, bent, v+site_velocity, site_error, origin_error
        geo, bent, velocity, site_error, origin_error = cache[key]
        corrected = geo.copy() if returned & e.FLG_NOGDEFL else bent.copy()
        if not returned & e.FLG_NOABERR and not center & (e.FLG_BARYCTR | e.FLG_HELCTR):
            radius = norm(corrected)
            unit = corrected / radius
            beta = velocity / C
            u = unit + beta - np.dot(unit, beta) * unit
            corrected = u / norm(u) * radius
        # Compare the independent vector correction in the requested public frame,
        # anchored by the corresponding uncorrected public ray. Sidereal offsets
        # cancel; the frame rotation is evaluated independently from the poles.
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
                origin_error_km=origin_error,
                expected=expected.tolist(),
                actual=candidate[:3].tolist(),
                radius_error_au=float(abs(candidate[2] - expected[2])) if metric == "angle_arcsec" else None,
            )
        )
    assert out
    for r in out:
        if r['metric'] == 'vector_km':
            assert r['residual'] <= .0001
        else:
            assert r['residual'] <= 2e-5 and r['radius_error_au'] <= 1e-12, r
    print(json.dumps(dict(count=len(out), assist=assist, build=build, rows=out), allow_nan=False))
    n16.close()
    if kernel:
        kernel.close()
