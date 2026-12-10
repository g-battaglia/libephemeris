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

    # Solar denominator-floor transition in the apparent Pallas ray. Use
    # independent TT samples strictly local to the reported epoch.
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
