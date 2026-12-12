"""Finite-observer and finite-source regressions on the installed numerical provider."""
import math
import hashlib
import shutil
import os
from pathlib import Path
import subprocess
import sys


def probe():
    import libephemeris as ep
    from libephemeris.tracing import start_tracing

    ep.set_network_policy('sealed')
    ep.set_auto_spk_download(False)
    ep.set_precision_tier('medium')
    ep.set_iers_delta_t_enabled(False)
    ep.set_calc_mode('skyfield')
    ep.set_topo(162.95440538816246, -7.60826757900189, 0.)
    frame = ep.FLG_J2000 | ep.FLG_XYZ | ep.FLG_EQUATORIAL | ep.FLG_SPEED

    def state(ut, body, flags):
        token = start_tracing()
        try:
            x, returned = ep.calc_ut(ut, body, frame | flags)
            assert ep.get_trace_results().get(body) == 'ASSIST'
            assert returned & (frame | flags) == frame | flags
            assert all(map(math.isfinite, x))
            return x
        finally:
            token.reset()

    # ITRS WGS84 site rotated to GCRS with ERFA c2t06a, xp=yp=0,
    # TT = UT1 + model Delta T. Allow metres for reference ellipsoid/frame
    # convention differences; a skipped, doubled or sign-flipped site misses by Mm.
    for ut, site, body in [(2486299.3096740344, (-2255599.566, -5909142.467, -818654.403), ep.CHIRON),
                           (2451545., (725049.466, 6280671.778, -838662.274), ep.CERES)]:
        geo = state(ut, body, ep.FLG_TRUEPOS)
        topo = state(ut, body, ep.FLG_TRUEPOS | ep.FLG_TOPOCTR)
        offset = [(a-b)*149597870700. for a,b in zip(geo[:3], topo[:3])]
        assert math.dist(offset, site) < 5., (body, ut, offset)

    # DE440 Earth at reception minus Sun at closest approach, ICRS AU.
    # Finite-source solar bending at first post-Newtonian order (IAU SOFA ld).
    # Use the measured *unbent ray* only as input geometry, not an expected place.
    ut = 2442887.2465890013
    pe = (-0.87720029, -0.44883604, -0.19462768)
    def unit(v):
        return [c / math.hypot(*v) for c in v]
    def dot(u,v):
        return sum(a*b for a,b in zip(u,v))
    straight = state(ut, ep.CHIRON, ep.FLG_NOABERR | ep.FLG_NOGDEFL)[:3]
    bent = unit(state(ut, ep.CHIRON, ep.FLG_NOABERR)[:3])
    p, e, q = unit(straight), unit(pe), unit([a+b for a,b in zip(straight, pe)])
    w = 1.97412574336e-8 / (math.hypot(*pe) * (1 + dot(q,e)))
    expected = [w*(dot(p,q)*a-dot(p,e)*b) for a,b in zip(e,q)]
    # Solar-only oracle; Jupiter and Saturn contribute a few microarcseconds here.
    assert math.dist([a-b for a,b in zip(bent,p)], expected)*206264.80625 < 2e-5

    # Dates on both sides of internal DE records, including the ULPs
    # where rounding a split TDB centre used to lose the derivative.
    for join in (2451548.5, 2451184.5):
        for origin in (0, ep.FLG_BARYCTR, ep.FLG_HELCTR):
            flags = ep.FLG_TRUEPOS | ep.FLG_J2000 | origin
            for step in range(-2, 3):
                tt = join + step * math.ulp(join)
                pv = ep.calc(tt, ep.PALLAS, flags | ep.FLG_SPEED)[0]
                assert all(map(math.isfinite, pv))
                assert pv[:3] == ep.calc(tt, ep.PALLAS, flags)[0][:3]

    for tt in (2688976.47, 2688976.499):
        pv = ep.calc(tt, ep.CERES, ep.FLG_HELCTR | ep.FLG_SPEED)[0]
        assert pv[:3] == ep.calc(tt, ep.CERES, ep.FLG_HELCTR)[0][:3]
        assert all(map(math.isfinite, pv)) and pv[3] > 0

    # Solar denominator-floor transition in the apparent Pallas ray. Use
    # independent TT samples strictly local to the reported epoch.
    for epoch in (2488141.77625, 2488141.83625):
        flags = ep.FLG_EQUATORIAL | ep.FLG_J2000 | ep.FLG_NOABERR
        pv = ep.calc(epoch, ep.PALLAS, flags | ep.FLG_SPEED)[0]
        straight = ep.calc(epoch, ep.PALLAS, flags | ep.FLG_NOGDEFL)[0]
        assert pv[2] == straight[2]
        h = 1 / 256
        a, b, c, d = [ep.calc(epoch+n*h, ep.PALLAS, flags)[0][2] for n in (-2,-1,1,2)]
        assert abs((8*(c-b)-(d-a))/(12*h) - pv[5])*149597870.7 < .001

    tt = 2488141.77625
    flags = ep.FLG_EQUATORIAL | ep.FLG_J2000 | ep.FLG_NOABERR
    token = start_tracing()
    try:
        center, _ = ep.calc(tt, ep.PALLAS, flags | ep.FLG_SPEED)
        assert ep.get_trace_results().get(ep.PALLAS) == 'ASSIST'
        for h in (1/4096., 1/16384.):
            left, _ = ep.calc(tt-h, ep.PALLAS, flags)
            right, _ = ep.calc(tt+h, ep.PALLAS, flags)
            for i in range(2):
                delta = math.remainder(right[i]-left[i], 360.) if i == 0 else right[i]-left[i]
                assert abs(center[i+3]-delta/(2*h))*3600 < .001
    finally:
        token.reset()

    # Independent local IVP and split DE440 projection references. The
    # geometric reception state is a shared anchor, not a separate orbit fit.
    # Independent scalar integrations have position noise on the scale of
    # this rate budget, so the TDB-clock RK4 projection oracle differentiates a continuous
    # relative trajectory instead. Retain the scalar diagnostic separately.
    ep.set_topo(12.5, 41.9, 50.)
    flags = ep.FLG_TOPOCTR | ep.FLG_EQUATORIAL | ep.FLG_J2000
    for tt, expected in [(2462240.45, (-756.5848072149512, 15.79302854449319)),
                         (2462240.4534800546, (-713.3006142738543, -0.1269379338654588))]:
        token = start_tracing()
        try:
            value, returned = ep.calc(tt, ep.APOPHIS, flags | ep.FLG_SPEED)
            assert ep.get_trace_results().get(ep.APOPHIS) == 'ASSIST'
            assert returned & (flags | ep.FLG_SPEED) == flags | ep.FLG_SPEED
            assert all(map(math.isfinite, value))
            for actual, reference in zip(value[3:5], expected):
                assert abs(actual-reference)*3600 < .001, (tt, actual, reference)
            assert value[:3] == ep.calc(tt, ep.APOPHIS, flags)[0][:3]
        finally:
            token.reset()
    # The complete inertial frame must carry the same Cartesian tangent.
    # A half-day longitude extrapolation in the ecliptic tail used to wrap
    # the fast trajectory and even reverse its angular rate.
    ep.set_topo(151.2, -33.9, 42.)
    eps = math.radians(84381.406 / 3600.)
    def equator_to_ecliptic(vector):
        x, y, z = vector
        return (x, y*math.cos(eps) + z*math.sin(eps), -y*math.sin(eps) + z*math.cos(eps))
    for center in (0, ep.FLG_TOPOCTR):
        for tt in (2462240.0, 2462240.4, 2462240.45, 2462240.4534800546, 2462241.):
            flags = ep.FLG_J2000 | ep.FLG_XYZ | ep.FLG_SPEED | center
            token = start_tracing()
            try:
                eq, _ = ep.calc(tt, ep.APOPHIS, flags | ep.FLG_EQUATORIAL)
                ecl, _ = ep.calc(tt, ep.APOPHIS, flags)
                assert ep.get_trace_results().get(ep.APOPHIS) == 'ASSIST'
                assert ecl[:3] == ep.calc(tt, ep.APOPHIS, flags & ~ep.FLG_SPEED)[0][:3]
                assert math.dist(equator_to_ecliptic(eq[:3]), ecl[:3]) < 1e-15
                # Convert the original 0.001 arcsec/day rate budget to
                # transverse velocity at the actual apparent distance.
                assert math.dist(equator_to_ecliptic(eq[3:]), ecl[3:]) < math.hypot(*eq[:3])*math.radians(.001/3600)
            finally:
                token.reset()
    # TRUEPOS is a geometric relative ray even on a fast arc. The former
    # held scalar stencil could reject valid epochs or wrap a sidereal rate.
    ep.set_topo(12.5, 41.9, 50.)
    for extra in (0, ep.FLG_EQUATORIAL, ep.FLG_J2000,
                  ep.FLG_J2000 | ep.FLG_EQUATORIAL, ep.FLG_J2000 | ep.FLG_SIDEREAL):
        flags = ep.FLG_TRUEPOS | ep.FLG_TOPOCTR | extra
        for i in range(41):
            tt = 2462240.25 + i/80
            token = start_tracing()
            try:
                x, ret = ep.calc(tt, ep.APOPHIS, flags | ep.FLG_SPEED)
                assert ep.get_trace_results().get(ep.APOPHIS) == 'ASSIST'
                assert all(map(math.isfinite, x))
                assert x[:3] == ep.calc(tt, ep.APOPHIS, flags)[0][:3]
                assert ret & ep.FLG_SPEED
            finally:
                token.reset()
    # Same mathematical branch, but the broad stencil still has excessive
    # truncation error during smooth solar conjunction.
    flags = ep.FLG_EQUATORIAL | ep.FLG_J2000 | ep.FLG_NOABERR
    tt = 2488141.83625
    token = start_tracing()
    try:
        center, _ = ep.calc(tt, ep.PALLAS, flags | ep.FLG_SPEED)
        assert ep.get_trace_results().get(ep.PALLAS) == 'ASSIST'
        for h in (1/4096., 1/8192.):
            a,b,c,d = [ep.calc(tt+n*h, ep.PALLAS, flags)[0] for n in (-2,-1,1,2)]
            for i in range(2):
                delta = lambda x,y: math.remainder(x[i]-y[i],360.) if i==0 else x[i]-y[i]
                expected=(8*delta(c,b)-delta(d,a))/(12*h)
                assert abs(center[i+3]-expected)*3600 < .001
    finally:
        token.reset()
    ep.set_topo(162.95440538816246, -7.60826757900189, 0.)

    # The ray here is just below the Earth limb-model switch. A broad stencil
    # of independent calls straddles the discontinuity and is not a derivative.
    # Stay on the central branch at two independent, exactly represented steps.
    flags = ep.FLG_TOPOCTR
    center = state(ut, ep.CHIRON, flags)
    # The integrated acquisition and projection must agree on center priority.
    combined, returned = ep.calc_ut(ut, ep.CHIRON, frame | flags | ep.FLG_HELCTR | ep.FLG_BARYCTR)
    assert combined == center
    assert returned & ep.FLG_TOPOCTR and not returned & (ep.FLG_HELCTR | ep.FLG_BARYCTR)
    for h in (1/65536., 1/131072.):
        left2, left, right, right2 = [state(ut+n*h, ep.CHIRON, flags) for n in (-2,-1,1,2)]
        velocity = [(8*(right[i]-left[i])-(right2[i]-left2[i]))/(12*h) for i in range(3)]
        # AU/day: 1e-8 corresponds to about 0.017 m/s. Includes the independent
        # scalar-UT sampling, binary64 cancellation, and model clock slope.
        assert math.dist(velocity, center[3:]) < 1e-8


def test_assist_observer_offline(tmp_path):
    from data_paths import DATA_ROOT
    import pytest
    (tmp_path/'assist').mkdir()
    pins = {
        'de440.bsp': 'a4ce9bf9b3282becc9f4b2ac3cebe03a2ae7599981aabd7265fd8482fff7c4b5',
        'assist/linux_p1550p2650.440': '29915576d0a6555766b99485ac3056ee415e86df4fce282611c31afb329ad062',
        'assist/sb441-n16.bsp': '919d612ce3c72a78fc7158f9120156542d0f21e6b8b052e4c1339c759747fd90',
    }
    for name, sha in pins.items():
        if not (DATA_ROOT/name).is_file():
            pytest.skip(f'missing optional numerical input: {name}')
        shutil.copyfile(DATA_ROOT/name, tmp_path/name)
        with (tmp_path/name).open('rb') as stream:
            assert hashlib.file_digest(stream, 'sha256').hexdigest() == sha
    env = {k:v for k,v in os.environ.items() if not k.startswith('LIBEPHEMERIS_')}
    env.update(ASSIST_DIR=str(tmp_path/'assist'), LIBEPHEMERIS_DATA_DIR=str(tmp_path), LIBEPHEMERIS_CONFIG=str(tmp_path/'absent.toml'),
               LIBEPHEMERIS_ENV_FILE=str(tmp_path/'absent.env'))
    subprocess.run([sys.executable, '-I', str(Path(__file__).resolve())], env=env, check=True)


if __name__ == '__main__':
    probe()
