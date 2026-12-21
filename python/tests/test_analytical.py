"""Offline contracts for the v5 position routes, in fresh native runtimes."""

import hashlib
import subprocess
import sys
import textwrap

import pytest

from data_paths import ASSIST_INPUTS, DATA_ROOT, probe_environment


def run_isolated(tmp_path, source, **settings):
    """Use an empty data root; never inherit a developer's real kernels."""
    environment = probe_environment(tmp_path, LIBEPHEMERIS_NETWORK_POLICY='sealed', **settings)
    script = 'import libephemeris as e\nimport math\n' + textwrap.dedent(source)
    subprocess.run([sys.executable, '-I', '-c', script], cwd=tmp_path, env=environment,
                   check=True, timeout=60)


@pytest.mark.parametrize('name', ['jpl', 'skyfield'])
def test_jpl_alias_round_trip_and_reset(tmp_path, name):
    run_isolated(tmp_path, f'''
        assert e.get_calc_mode() == '{name}'
        for mode in ('jpl', 'skyfield', 'analytical', 'auto'):
            e.set_calc_mode(' ' + mode.upper() + ' ')
            assert e.get_calc_mode() == mode
            assert e.get_horizons_client() is None
        e.set_calc_mode(None)
        assert e.get_calc_mode() == '{name}'
    ''', LIBEPHEMERIS_MODE=name)


def test_auto_never_needs_a_remote_fallback(tmp_path):
    run_isolated(tmp_path, '''
        def calculate(mode, jd):
            e.set_calc_mode(mode)
            token = e.start_tracing()
            try:
                value = e.calc(jd, e.MARS, e.FLG_SPEED)
                return value, e.get_trace_results()[e.MARS]
            finally:
                token.reset()

        modern = calculate('auto', 2451545.)
        assert modern[1] == 'LEB'
        early = calculate('auto', 2341972.5)
        assert early[1] == 'DE441-H1'
        assert early == calculate('analytical', 2341972.5)
        assert calculate('analytical', 2451545.)[1] == 'DE441-H1'
        assert e.get_horizons_client() is None
        for mode in ['leb', 'jpl', 'skyfield']:
            try:
                calculate(mode, 2341972.5)
            except Exception as error:
                assert not isinstance(error, (KeyError, AssertionError)), error
            else:
                raise AssertionError(f'forced {mode} must not substitute a different provider')
    ''')
    assert not list(tmp_path.rglob('*.bsp'))


def test_auto_uses_the_local_kernel_only_between_coverage_misses(tmp_path):
    """The same local inventory must exercise all three legs, in order."""
    kernel = DATA_ROOT / 'de440.bsp'
    if not kernel.is_file():
        pytest.skip('optional DE440 kernel unavailable')
    with kernel.open('rb') as stream:
        assert hashlib.file_digest(stream, 'sha256').hexdigest() == ASSIST_INPUTS[kernel.name]
    run_isolated(tmp_path, '''
        for jd, mode, source in [(2451545., 'leb', 'LEB'),
                                 (2341972.5, 'jpl', 'Skyfield'),
                                 (2123456., 'analytical', 'DE441-H1')]:
            e.set_calc_mode('auto')
            token = e.start_tracing()
            try:
                state = e.calc(jd, e.MARS, e.FLG_SPEED)
                assert e.get_trace_results()[e.MARS] == source
            finally:
                token.reset()
            e.set_calc_mode(mode)
            assert state == e.calc(jd, e.MARS, e.FLG_SPEED)
    ''', LIBEPHEMERIS_EPHEMERIS=str(kernel))


def test_auto_does_not_hide_an_invalid_explicit_kernel(tmp_path):
    run_isolated(tmp_path, '''
        from pathlib import Path
        e.set_calc_mode('auto')
        for expected in (e.SPKNotFoundError, e.SPKEvaluationError):
            if expected is e.SPKEvaluationError:
                Path('selected.bsp').write_bytes(b'not a DAF file')
            try:
                e.set_ephemeris_file(str(Path('selected.bsp').resolve()))
                e.calc(2341972.5, e.MARS, e.FLG_SPEED)
            except expected:
                continue
            raise AssertionError('analytical fallback masked the selected kernel error')
    ''')


def test_harmonic_geometric_tangent_tracks_the_returned_position(tmp_path):
    """Differentiate positions independently, including a blend and moving frames."""
    run_isolated(tmp_path, '''
        e.set_calc_mode('analytical')
        fixed = e.FLG_XYZ | e.FLG_EQUATORIAL | e.FLG_ICRS | e.FLG_J2000 | e.FLG_NONUT
        blend = -3100015.5 + 0.235 * (8000016.5 + 3100015.5)
        for jd in (2451545., blend, 7000000.):
            for body in (e.MOON, e.MERCURY, e.JUPITER, e.PLUTO):
                for frame in (fixed, fixed | e.FLG_BARYCTR, e.FLG_XYZ | e.FLG_HELCTR, 0):
                    flags = e.FLG_TRUEPOS | frame
                    position = lambda t: e.calc(t, body, flags)[0][:3]
                    state, returned = e.calc(jd, body, flags | e.FLG_SPEED)
                    assert returned & e.FLG_SPEED and state[:3] == position(jd)
                    h = 1 / 32
                    a, b, c, d = (position(jd + i*h) for i in (-2, -1, 1, 2))
                    for i in range(3):
                        angular = not frame and i < 2
                        delta = lambda x, y: math.remainder(x-y, 360) if angular else x-y
                        estimate = (8*delta(c[i], b[i]) - delta(d[i], a[i])) / (12*h)
                        assert abs(estimate - state[i+3]) < (2e-6 if angular else 2e-9), (
                            jd, body, frame, i, estimate, state[i+3])
    ''')


def test_analytical_context_and_units(tmp_path):
    run_isolated(tmp_path, '''
        e.set_calc_mode('analytical')
        e.set_leb_file('never-open-this.leb2')
        e.set_topo(12.5, 41.9, 50.)
        ctx = e.EphemerisContext()
        for body in range(e.SUN, e.PLUTO + 1):
            for jd in (-3100015.5, 625332.5, 1721425.5, 2451545., 2817152., 8000016.5):
                values, flags = e.calc(jd, body, e.FLG_SPEED)
                assert flags & e.FLG_SPEED
                assert all(map(math.isfinite, values))
                assert 0 <= values[0] < 360 and values[2] > 0
                assert values[:3] == e.calc(jd, body, 0)[0][:3]
        for flags in (0, e.FLG_XYZ, e.FLG_EQUATORIAL, e.FLG_SIDEREAL, e.FLG_TOPOCTR):
            values, _ = e.calc_ut(2341972.5, e.MOON, flags | e.FLG_SPEED)
            assert all(map(math.isfinite, values))
        assert ctx.calc_ut(2341972.5, e.MARS, e.FLG_SPEED) == e.calc_ut(2341972.5, e.MARS, e.FLG_SPEED)
        for body in (e.TRUE_NODE, e.MEAN_NODE, e.MEAN_APOG, e.OSCU_APOG, -e.TRUE_NODE):
            for jd in (-2000000., 2287184.5, 2688953.5, 7000000.):
                values, flags = e.calc(jd, body, e.FLG_SPEED)
                assert flags & e.FLG_SPEED and all(map(math.isfinite, values))
        for jd, body in [(-3100016., e.MOON), (8000017., e.MARS), (2451545., e.CERES)]:
            try:
                e.calc(jd, body, 0)
            except Exception as error:
                assert 'never-open-this' not in str(error)
            else:
                raise AssertionError((jd, body))
    ''')
