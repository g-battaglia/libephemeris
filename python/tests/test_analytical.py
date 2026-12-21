"""Offline contracts for the v5 position routes, in fresh native runtimes."""

import hashlib

import pytest

from data_paths import ASSIST_INPUTS, DATA_ROOT, run_isolated


@pytest.mark.parametrize('name', ['jpl', 'skyfield'])
def test_jpl_alias_round_trip_and_reset(tmp_path, name):
    run_isolated(tmp_path, f'''
        assert e.get_calc_mode() == '{name}'
        e.set_calc_mode(' SKYFIELD ')
        assert e.get_calc_mode() == 'skyfield'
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
            e.set_ephemeris_file(str(Path('selected.bsp').resolve()))
            for calc in (e.calc, e.calc_ut):
                for body in (e.MARS, e.TRUE_NODE, -e.TRUE_NODE, e.OSCU_APOG):
                    try:
                        calc(2341972.5, body, e.FLG_SPEED)
                    except expected:
                        continue
                    raise AssertionError(('selected kernel error masked', body))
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


def test_analytical_public_range_and_independent_lunar_models(tmp_path):
    """The internal emission margin must never extend public TT coverage."""
    run_isolated(tmp_path, '''
        e.set_calc_mode('analytical')
        e.set_ephemeris_file('missing.bsp')
        e.set_leb_file('missing.leb2')
        for body in (None, e.SUN, e.PLUTO, e.TRUE_NODE, -e.TRUE_NODE, e.OSCU_APOG):
            args = () if body is None else (body,)
            for limit in (-3100015.5, 8000016.5):
                e.validate_jd_range(limit, *args)
                outside = math.nextafter(limit, math.copysign(math.inf, limit))
                for invalid in (outside, math.nan, math.inf, -math.inf):
                    try:
                        e.validate_jd_range(invalid, *args)
                    except e.EphemerisRangeError:
                        continue
                    raise AssertionError((body, invalid))
                if body is not None:
                    try:
                        e.calc(outside, body, e.FLG_SPEED)
                    except e.EphemerisRangeError:
                        continue
                    raise AssertionError(('padding exposed', body, outside))
        for body in (e.MEAN_NODE, -e.MEAN_NODE, e.MEAN_APOG):
            e.validate_jd_range(8000017., body)
            assert all(map(math.isfinite, e.calc(8000017., body, e.FLG_SPEED)[0]))
            # The descending node retains its antipodal longitude even at zero range.
            longitude = 180. if body == -e.MEAN_NODE else 0.
            assert e.calc(8000017., body, e.FLG_HELCTR)[0] == (longitude,) + (0.,) * 5
        for body in (e.INTP_APOG, e.INTP_PERG):
            e.validate_jd_range(2451545., body)
            try:
                e.validate_jd_range(7000000., body)
            except e.EphemerisRangeError:
                continue
            raise AssertionError('interpolated model inherited the planetary domain')
    ''')


def test_analytical_centre_priority_and_anchor_coverage(tmp_path):
    """Only a genuine centre zero can bypass the harmonic epoch check."""
    run_isolated(tmp_path, '''
        e.set_calc_mode('analytical')
        e.set_topo(12.5, 41.9, 25.)
        e.set_sid_mode(e.SIDM_TRUE_CITRA)
        for body in (e.TRUE_NODE, -e.TRUE_NODE, e.OSCU_APOG):
            for centre in (e.FLG_HELCTR, e.FLG_BARYCTR):
                flags = e.FLG_TOPOCTR | centre
                token = e.start_tracing()
                try:
                    actual = e.calc(2451545., body, flags)
                    assert e.get_trace_results()[body] == 'DE441-H1'
                    assert actual == e.calc(2451545., body, e.FLG_TOPOCTR)
                finally:
                    token.reset()
                for t in (-3100015.75, 8000016.75):
                    for point, bits in ((body, flags), (e.MEAN_NODE, e.FLG_SIDEREAL)):
                        try:
                            e.calc(t, point, bits)
                        except e.EphemerisRangeError:
                            continue
                        raise AssertionError(('physical samples leaked', t, point, bits))
                    assert e.calc(t, body, centre | e.FLG_SIDEREAL)[0][2] == 0.
    ''')


def test_analytical_anchor_rate_uses_the_same_terminal_cell_as_position(tmp_path):
    """The last truncated 16-day cell requires an exact ray and tangent."""
    run_isolated(tmp_path, '''
        e.set_calc_mode('analytical')
        e.set_sid_mode(e.SIDM_TRUE_CITRA)
        for flags in (e.FLG_TRUEPOS, e.FLG_NOGDEFL):
            for jd in (-3100015.5, 8000016., 8000016.25, 8000016.5):
                _, offset = e.get_ayanamsa_ex(jd, flags)
                tropical = e.calc(jd, e.MARS, flags)[0][0]
                sidereal = flags | e.FLG_SIDEREAL
                state = e.calc(jd, e.MARS, sidereal | e.FLG_SPEED)[0]
                assert state[:3] == e.calc(jd, e.MARS, sidereal)[0][:3]
                assert abs(math.remainder(tropical - state[0] - offset, 360)) < 1e-6
                # Stay within one cell and never sample outside public coverage.
                h = -1/128 if jd == 8000016.5 else 1/128
                delta = lambda i: math.remainder(e.calc(jd+i*h, e.MARS, sidereal)[0][0] - state[0], 360)
                estimate = (48*delta(1) - 36*delta(2) + 16*delta(3) - 3*delta(4)) / (12*h)
                assert abs(estimate - state[3]) < 2e-6, (jd, flags, estimate, state)
    ''')


def test_analytical_anchors_and_unavailable_operations(tmp_path):
    """True Citra uses the same embedded anchor for positions and houses."""
    run_isolated(tmp_path, '''
        e.set_calc_mode('analytical')
        e.set_ephemeris_file('missing.bsp')
        e.set_leb_file('missing.leb2')
        e.set_sid_mode(e.SIDM_TRUE_CITRA)
        t = 2451545.
        offset = e.get_ayanamsa_ut(t)
        assert 23 < offset < 25
        for flags in (0, e.FLG_NONUT):
            tropical = e.calc_ut(t, e.MARS, flags)[0][0]
            sidereal = e.calc_ut(t, e.MARS, flags | e.FLG_SIDEREAL)[0][0]
            _, true_offset = e.get_ayanamsa_ex_ut(t, flags)
            assert abs(math.remainder(tropical - sidereal - true_offset, 360)) < 1e-6
        cusps, angles = e.houses_ex(t, 41.9, 12.5, 80, e.FLG_SIDEREAL)
        assert all(map(math.isfinite, cusps + angles))
        for fn, args in [(e.fixstar_ut, ('Spica', t)), (e.sol_eclipse_when_glob, (t,)),
                         (e.rise_trans, (t, e.SUN, e.CALC_RISE, (12.5, 41.9, 0.)))]:
            try:
                fn(*args)
            except e.ConfigurationError as error:
                assert 'analytical mode' in str(error), error
            else:
                raise AssertionError(fn)
    ''')


@pytest.mark.parametrize('mode', ['auto', 'analytical'])
def test_apparent_speed_at_harmonic_endpoints(tmp_path, mode):
    """One-sided fourth-order differences never ask for out-of-domain positions."""
    run_isolated(tmp_path, '''
        e.set_topo(12.5, 41.9, 25.)
        for jd in (-3100015.5, -3100015.4, -3100015.3, -3100015.25, 8000016.5):
            h = math.copysign(1 / 256, -jd)
            for flags in (0, e.FLG_NOABERR, e.FLG_TOPOCTR, e.FLG_HELCTR, e.FLG_BARYCTR):
                state, returned = e.calc(jd, e.PLUTO, flags | e.FLG_SPEED)
                points = [e.calc(jd + i*h, e.PLUTO, flags)[0][:3] for i in range(5)]
                assert returned & e.FLG_SPEED and state[:3] == points[0]
                for axis in range(3):
                    differences = [p[axis] - state[axis] for p in points]
                    if axis == 0:
                        differences = [math.remainder(d, 360) for d in differences]
                    estimate = sum(w*d for w, d in zip((-25, 48, -36, 16, -3), differences)) / (12*h)
                    assert abs(state[axis+3] - estimate) < 1e-8, (jd, flags, axis, estimate, state)
    ''', LIBEPHEMERIS_MODE=mode)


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
