"""ASSIST origin closure against independently evaluated DE440 ICRS vectors."""
import hashlib
import shutil
import math
import os
from pathlib import Path
import subprocess
import sys

# DE440, J2000 TT, km and km per TT day (TDB clock from ERFA dtdb).
EARTH = (-27566740.47984819, 132361381.154043, 57418653.28646788,
         -2573419.46474107, -434570.72970646067, -188407.73400680884)
SUN = (-1067706.8053818783, -396036.1847947842, -138065.18428635944,
       804.606214719367, -1011.0101298144068, -453.709400281767)
PINS = {
    'de440.bsp': 'a4ce9bf9b3282becc9f4b2ac3cebe03a2ae7599981aabd7265fd8482fff7c4b5',
    'assist/linux_p1550p2650.440': '29915576d0a6555766b99485ac3056ee415e86df4fce282611c31afb329ad062',
    'assist/sb441-n16.bsp': '919d612ce3c72a78fc7158f9120156542d0f21e6b8b052e4c1339c759747fd90',
}


def probe():
    import libephemeris as ep
    from libephemeris.tracing import start_tracing

    ep.set_network_policy('sealed')
    ep.set_auto_spk_download(False)
    ep.set_precision_tier('medium')
    ep.set_iers_delta_t_enabled(False)
    ep.set_calc_mode('skyfield')
    frame = ep.FLG_EQUATORIAL | ep.FLG_XYZ | ep.FLG_J2000 | ep.FLG_NONUT | ep.FLG_ICRS
    base = frame | ep.FLG_TRUEPOS | ep.FLG_SPEED

    def state(body, tt, flags):
        token = start_tracing()
        try:
            x, returned = ep.calc(tt, body, flags)
            assert ep.get_trace_results().get(body) == 'ASSIST'
            assert all(map(math.isfinite, x))
            return x, returned
        finally:
            token.reset()

    au = 149597870.7
    for body in (ep.CHIRON, ep.CERES, ep.VESTA):
        tt = 2451545.
        bary, flags = state(body, tt, base | ep.FLG_BARYCTR)
        geo, _ = state(body, tt, base)
        helio, _ = state(body, tt, base | ep.FLG_HELCTR)
        for local, reference in ((geo, EARTH), (helio, SUN)):
            offset = [(a-b)*au for a,b in zip(bary, local)]
            assert math.dist(offset[:3], reference[:3]) < .1
            assert math.dist(offset[3:], reference[3:]) < .01
        assert flags & ep.FLG_BARYCTR
        assert not flags & ep.FLG_HELCTR
        assert state(body, tt, base | ep.FLG_HELCTR | ep.FLG_BARYCTR) == (bary, flags)
        # Preserve the central position when no derivative is requested.
        plain, _ = state(body, tt, (base & ~ep.FLG_SPEED) | ep.FLG_BARYCTR)
        assert plain[:3] == bary[:3] and plain[3:] == (0., 0., 0.)
        # SSB apparent output has finite source emission time, but not
        # terrestrial aberration or observer-relative gravitational bending.
        f = frame | ep.FLG_BARYCTR
        apparent, _ = state(body, tt, f | ep.FLG_SPEED)
        toggled, _ = state(body, tt, f | ep.FLG_SPEED | ep.FLG_NOABERR | ep.FLG_NOGDEFL)
        assert apparent == toggled
        p = bary[:3]
        for _ in range(2):
            p = state(body, tt-math.hypot(*p)/173.14463267424, f | ep.FLG_TRUEPOS)[0][:3]
        # Force Sun versus main Sun samples have distinct clock conventions.
        # The finite-source ray check allows 0.3 km, not an exact word equality.
        assert math.dist(p, apparent[:3])*au < .3


def probe_without_main(expect_unavailable=False):
    """A retained SSB trajectory needs no reception observer from DE440."""
    import libephemeris as ep
    from libephemeris.tracing import start_tracing
    ep.set_network_policy('sealed')
    ep.set_auto_spk_download(False)
    ep.set_precision_tier('medium')
    ep.set_calc_mode('skyfield')
    flags = ep.FLG_BARYCTR | ep.FLG_J2000 | ep.FLG_SPEED
    if expect_unavailable:
        assert not ep.check_assist_data_available()
        for strict in (False, True):
            ep.set_strict_precision(strict)
            for body in (ep.CHIRON, ep.CERES):
                try:
                    ep.calc(2451545., body, flags)
                except ep.NetworkSealedError:
                    continue
                raise AssertionError('declined ASSIST must preserve required main-image refusal')
        return
    token = start_tracing()
    try:
        value, returned = ep.calc(2451545., ep.CHIRON, flags)
        assert ep.get_trace_results().get(ep.CHIRON) == 'ASSIST'
        assert all(map(math.isfinite, value)) and returned & ep.FLG_BARYCTR
        print(repr((value, returned)))
    finally:
        token.reset()


def test_assist_origin_offline(tmp_path):
    from data_paths import DATA_ROOT
    import pytest
    for name, sha in PINS.items():
        source = DATA_ROOT/name
        if not source.is_file():
            pytest.skip(f'missing optional numerical input: {name}')
        target = tmp_path/name
        target.parent.mkdir(exist_ok=True, parents=True)
        shutil.copyfile(source, target)
        with target.open('rb') as stream:
            assert hashlib.file_digest(stream, 'sha256').hexdigest() == sha
    env = {k:v for k,v in os.environ.items() if not k.startswith('LIBEPHEMERIS_')}
    env.update(ASSIST_DIR=str(tmp_path/'assist'), LIBEPHEMERIS_DATA_DIR=str(tmp_path), LIBEPHEMERIS_CONFIG=str(tmp_path/'absent.toml'),
               LIBEPHEMERIS_ENV_FILE=str(tmp_path/'absent.env'))
    subprocess.run([sys.executable, '-I', str(Path(__file__).resolve())], env=env, check=True)
    # Separate cold process: no main image, only the authenticated force files.
    command = [sys.executable, '-I', str(Path(__file__).resolve()), '--no-main']
    with_main = subprocess.check_output(command, env=env, cwd=tmp_path)
    (tmp_path/'de440.bsp').unlink()
    without_main = subprocess.check_output(command, env=env, cwd=tmp_path)
    assert without_main == with_main
    # If ASSIST is not available, the original fallback still requires main
    # data and must not silently return a different origin or fabricated state.
    empty = tmp_path/'empty'
    empty.mkdir()
    env.update(ASSIST_DIR=str(empty), HOME=str(empty), USERPROFILE=str(empty))
    subprocess.run([*command, '--no-assist'], env=env, cwd=empty, check=True)


if __name__ == '__main__':
    if '--no-main' in sys.argv:
        probe_without_main('--no-assist' in sys.argv)
    else:
        probe()
