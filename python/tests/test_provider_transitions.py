"""Exercise provider boundaries without downloading a reference ephemeris."""

import struct

import pytest

from data_paths import PUBLISHED_CORE_LEB, run_isolated


def moving_main(epoch):
    """Build a small type-2 SPK with a distinctly inclined lunar orbit.

    Linear segments are routing probes, not astronomical reference states.
    Positions are km at the midpoint and velocities are km per second.
    """
    segments = [
        (10, 0, (1.5e7, 0., 1e6), (1., 1., 0.)),
        (3, 0, (1.5e8, 1.e6, 1.e5), (0., 30., 2.)),
        (399, 3, (0., -4700., 0.), (.012, 0., 0.)),
        (301, 3, (0., 384000., 0.), (-1., 0., .3)),
        (4, 0, (-2.e8, 3.e7, 0.), (0., -20., 0.)),
    ]
    raw = bytearray(4096)
    raw[:8] = b'DAF/SPK '
    struct.pack_into('<ii', raw, 8, 2, 6)
    raw[16:76] = b' ' * 60
    struct.pack_into('<iii', raw, 76, 2, 2, 385 + 12 * len(segments))
    raw[88:96] = b'LTL-IEEE'
    struct.pack_into('<ddd', raw, 1024, 0., 0., float(len(segments)))
    mid, half = (epoch - 2451545.) * 86400, 1.e8
    for index, (target, center, pos, vel) in enumerate(segments):
        address = 385 + 12 * index
        struct.pack_into('<ddiiiiii', raw, 1048 + 40 * index, mid - half, mid + half,
                         target, center, 1, 2, address, address + 11)
        struct.pack_into('40s', raw, 2048 + 40 * index, b'MOVING'.ljust(40))
        coefficients = [x for p, v in zip(pos, vel) for x in (p, v * half)]
        struct.pack_into('<12d', raw, 8 * (address - 1), mid, half, *coefficients,
                         mid - half, 2 * half, 8., 1.)
    return raw


def test_true_nodes_keep_one_source_and_one_antipode(tmp_path):
    kernel = tmp_path / 'motion.bsp'
    kernel.write_bytes(moving_main(2341972.5))
    run_isolated(tmp_path, '''
        e.set_calc_mode('auto')
        for jd, expected in [(2451545., 'LEB'), (2341972.5, 'Skyfield'), (2123456., 'DE441-H1')]:
            for calc in (e.calc, e.calc_ut):
                for frame in (0, e.FLG_XYZ, e.FLG_SIDEREAL, e.FLG_XYZ | e.FLG_EQUATORIAL):
                    token = e.start_tracing()
                    try:
                        north, nf = calc(jd, e.TRUE_NODE, frame | e.FLG_SPEED)
                        south, sf = calc(jd, -e.TRUE_NODE, frame | e.FLG_SPEED)
                        trace = e.get_trace_results()
                        assert trace[e.TRUE_NODE] == trace[-e.TRUE_NODE] == expected, (jd, trace)
                        assert nf == sf
                        if frame & e.FLG_XYZ:
                            assert south == tuple(-v for v in north), (jd, north, south)
                        else:
                            lon, lat, r, dl, db, dr = north
                            assert south == ((lon + 180.) % 360., -lat, r, dl, -db, dr)
                    finally:
                        token.reset()
    ''', LIBEPHEMERIS_EPHEMERIS=str(kernel))


@pytest.mark.parametrize('reader', ['owned', 'indexed'])
def test_partial_inventory_allows_a_complete_jpl_retry(tmp_path, reader):
    kernel = tmp_path / 'motion.bsp'
    kernel.write_bytes(moving_main(2451545.))
    empty = tmp_path / 'partial.leb2'
    # LEB2 v1 with an empty body-index section, not a corrupt file.
    empty.write_bytes(struct.pack('<4sII4xdd8xI28xQ8x', b'LEB2', 1, 1, 2400000., 2500000., 1, 88))
    run_isolated(tmp_path, '''
        for calc in (e.calc, e.calc_ut):
            for body in (e.TRUE_NODE, -e.TRUE_NODE, e.OSCU_APOG):
                e.set_calc_mode('auto')
                token = e.start_tracing()
                try:
                    actual = calc(2451545., body, e.FLG_SPEED)
                    assert e.get_trace_results()[body] == 'Skyfield'
                finally:
                    token.reset()
                e.set_calc_mode('jpl')
                assert actual == calc(2451545., body, e.FLG_SPEED)
    ''', LIBEPHEMERIS_LEB=str(empty), LIBEPHEMERIS_LEB_READER=reader,
        LIBEPHEMERIS_EPHEMERIS=str(kernel))


@pytest.mark.parametrize('reader', ['owned', 'indexed'])
@pytest.mark.parametrize('broken', ['core', 'companion'])
def test_optional_inventory_failure_discards_the_composite(tmp_path, reader, broken):
    directory = tmp_path / 'leb'
    directory.mkdir()
    primary = directory / 'base_core.leb2'
    if broken == 'core':
        primary.write_bytes(b'truncated')
    else:
        # A structurally valid but unpinned primary has no manifest guard.
        primary.write_bytes(PUBLISHED_CORE_LEB.read_bytes() + b'\0')
        (directory / 'base_exotics.leb2').write_bytes(b'truncated')
    kernel = tmp_path / 'motion.bsp'
    kernel.write_bytes(moving_main(2451545.))
    run_isolated(tmp_path, '''
        e.set_calc_mode('auto')
        for api in (e, e.EphemerisContext()):
            assert api.get_leb_reader() is None
            token = e.start_tracing()
            try:
                api.calc(2451545., e.MARS, e.FLG_TRUEPOS)
                assert e.get_trace_results()[e.MARS] == 'Skyfield'
            finally:
                token.reset()
        e.set_calc_mode('leb')
        try:
            e.get_leb_reader()
        except e.DataNotFoundError:
            pass
        else:
            raise AssertionError('forced leb ignored a structurally invalid file')
    ''', LIBEPHEMERIS_LEB_READER=reader, LIBEPHEMERIS_EPHEMERIS=str(kernel))


def test_analytical_pctr_refuses_regardless_of_kernel_availability(tmp_path):
    (tmp_path / 'valid.bsp').write_bytes(moving_main(2451545.))
    (tmp_path / 'invalid.bsp').write_bytes(b'corrupt')
    run_isolated(tmp_path, '''
        from pathlib import Path
        e.set_calc_mode('analytical')
        for name in ('missing.bsp', 'invalid.bsp', 'valid.bsp'):
            e.set_ephemeris_file(str(Path(name).resolve()))
            for api in (e, e.EphemerisContext()):
                try:
                    api.calc_pctr(2451545., e.MARS, e.EARTH, 0)
                except e.ConfigurationError as error:
                    assert 'calc_pctr' in str(error) and 'analytical' in str(error)
                else:
                    raise AssertionError('analytical silently selected an external source')
    ''')
