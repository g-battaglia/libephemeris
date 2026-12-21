"""Offline contracts for the v5 position routes, in fresh native runtimes."""

import os
import subprocess
import sys
import textwrap

import pytest


def run_isolated(tmp_path, source, **settings):
    """Use an empty data root; never inherit a developer's real kernels."""
    environment = {k: v for k, v in os.environ.items() if not k.startswith('LIBEPHEMERIS_')}
    environment.update(LIBEPHEMERIS_DATA_DIR=str(tmp_path),
                       LIBEPHEMERIS_CONFIG=str(tmp_path / 'absent.toml'),
                       LIBEPHEMERIS_ENV_FILE=str(tmp_path / 'absent.env'),
                       LIBEPHEMERIS_NETWORK_POLICY='sealed')
    environment.update(settings)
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
