"""The native-only node stencil must not change the stored edge policy."""
import hashlib
import os
from pathlib import Path
import shutil
import subprocess
import sys


def probe(path):
    import libephemeris as ep
    ep.set_network_policy('sealed')
    ep.set_auto_spk_download(False)
    ep.set_precision_tier('base')
    ep.set_calc_mode('leb')
    ep.set_leb_file(path)
    reader = ep.get_leb_reader()
    coverage = ep.get_reader_body_coverage(reader, ep.TRUE_NODE)
    assert coverage is not None
    reader.close()
    for tt, edge in [(coverage.jd_start + .01, True), (coverage.jd_start + .1, False),
                     (coverage.jd_end - .01, True), (coverage.jd_end - .1, False)]:
        for frame in (0, ep.FLG_EQUATORIAL, ep.FLG_J2000, ep.FLG_EQUATORIAL | ep.FLG_J2000):
            token = ep.start_tracing()
            try:
                speed, flags = ep.calc(tt, ep.TRUE_NODE, ep.FLG_SPEED | frame)
                assert ep.get_trace_results().get(ep.TRUE_NODE) == 'LEB'
                assert flags & ep.FLG_SPEED
                plain, _ = ep.calc(tt, ep.TRUE_NODE, frame)
                assert speed[:3] == plain[:3]
                assert (speed[3:] == (0., 0., 0.)) == edge
            finally:
                token.reset()


def test_stored_node_edge(tmp_path):
    import pytest
    from data_paths import DATA_ROOT
    source = DATA_ROOT/'leb/base_core.leb2'
    if not source.is_file():
        pytest.skip('optional data-v4 base core not present')
    target = tmp_path/'leb/base_core.leb2'
    target.parent.mkdir()
    shutil.copyfile(source, target)
    with target.open('rb') as stream:
        assert hashlib.file_digest(stream, 'sha256').hexdigest() == 'b891de02f82b68346046da67389fd3713aa81ab299287c632cb20cc396397964'
    env = {k:v for k,v in os.environ.items() if not k.startswith('LIBEPHEMERIS_')}
    env.update(LIBEPHEMERIS_DATA_DIR=str(tmp_path), LIBEPHEMERIS_CONFIG=str(tmp_path/'absent.toml'),
               LIBEPHEMERIS_ENV_FILE=str(tmp_path/'absent.env'))
    subprocess.run([sys.executable, '-I', str(Path(__file__).resolve()), str(target)], env=env, check=True)


def native_edges():
    import math
    import libephemeris as ep
    ep.set_network_policy('sealed')
    ep.set_auto_spk_download(False)
    ep.set_calc_mode('skyfield')
    ep.set_topo(12., 42., 0.)
    for tier, kernel, lower, upper in (('base', 'de440s.bsp', 2396752.5, 2506352.5),
                                       ('medium', 'de440.bsp', 2287184.5, 2688976.5)):
        ep.set_precision_tier(tier)
        ep.set_ephemeris_file(kernel)
        for margin in (.00015, .00005):
            for tt in (lower + margin, upper - margin):
                for frame in (0, ep.FLG_EQUATORIAL, ep.FLG_J2000):
                    flags = ep.FLG_TOPOCTR | frame
                    h = 1 / 32768
                    token = ep.start_tracing()
                    try:
                        state, _ = ep.calc(tt, ep.TRUE_NODE, flags | ep.FLG_SPEED)
                        left, right = (ep.calc(tt + dt, ep.TRUE_NODE, flags)[0] for dt in (-h, h))
                        assert ep.get_trace_results()[ep.TRUE_NODE] == 'Skyfield'
                    finally:
                        token.reset()
                    for i, tolerance in enumerate((6e-5/3600, 6e-5/3600, 1e-10)):
                        rate = math.remainder(right[i] - left[i], 360.) / (2*h)
                        assert abs(rate - state[i+3]) < tolerance, (tier, tt, frame, i, state, rate)


def test_native_node_edges():
    import pytest
    from data_paths import DATA_ROOT
    if not all((DATA_ROOT / kernel).is_file() for kernel in ('de440s.bsp', 'de440.bsp')):
        pytest.skip('requires DE440s and DE440')
    env = {k:v for k,v in os.environ.items() if not k.startswith('LIBEPHEMERIS_')}
    env.update(LIBEPHEMERIS_DATA_DIR=str(DATA_ROOT), LIBEPHEMERIS_CONFIG=str(DATA_ROOT/'absent.toml'),
               LIBEPHEMERIS_ENV_FILE=str(DATA_ROOT/'absent.env'))
    subprocess.run([sys.executable, '-I', str(Path(__file__).resolve())], env=env, check=True)


if __name__ == '__main__':
    native_edges() if len(sys.argv) == 1 else probe(sys.argv[1])
