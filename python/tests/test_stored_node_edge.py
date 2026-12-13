"""The native-only node stencil must not change the stored edge policy."""
import hashlib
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
    from data_paths import CURRENT_CORE_SHA256, DATA_ROOT, probe_environment
    source = DATA_ROOT/'leb/base_core.leb2'
    if not source.is_file():
        pytest.skip('optional data-v4 base core not present')
    target = tmp_path/'leb/base_core.leb2'
    target.parent.mkdir()
    shutil.copyfile(source, target)
    with target.open('rb') as stream:
        assert hashlib.file_digest(stream, 'sha256').hexdigest() == CURRENT_CORE_SHA256
    env = probe_environment(tmp_path)
    subprocess.run([sys.executable, '-I', str(Path(__file__).resolve()), str(target)], env=env, check=True)


def tier_seams():
    import math
    import libephemeris as ep
    ep.set_network_policy('sealed')
    ep.set_precision_tier('medium')
    ep.set_topo(12., 42., 0.)
    for mode in ('leb', 'auto'):
        ep.set_calc_mode(mode)
        for calc in (ep.calc, ep.calc_ut):
            for node in (ep.TRUE_NODE, ep.MEAN_NODE):
                for flags in (ep.FLG_SPEED3, ep.FLG_SPEED3 | ep.FLG_SPEED):
                    north, ret = calc(2506332.50005, node, flags)
                    south, echoed = calc(2506332.50005, -node, flags)
                    assert ret == echoed
                    assert south[3:] == (north[3], -north[4], north[5])
        for body in (ep.TRUE_NODE, -ep.TRUE_NODE, ep.OSCU_APOG):
            ordinary = .002 if body == ep.OSCU_APOG else .05
            for flags, half in ((ep.FLG_SPEED, ordinary), (ep.FLG_SPEED3, .0001),
                                (ep.FLG_SPEED | ep.FLG_TOPOCTR, .0001)):
                for boundary in (2396757.5, 2506332.5):
                    for tt in (boundary - half * .6, boundary, boundary + half * .4):
                        left, right = tt - half, tt + half
                        files = {Path(ep.get_body_coverage(abs(body), t).data_file).name
                                 for t in (left, right)}
                        assert {name.split('_')[0] for name in files} == {'base', 'medium'}
                        token = ep.start_tracing()
                        try:
                            pv = ep.calc(tt, body, flags)[0]
                            assert ep.get_trace_results()[body] == 'LEB'
                        finally:
                            token.reset()
                        a, b = (ep.calc(t, body, flags & ep.FLG_TOPOCTR)[0] for t in (left, right))
                        for i in range(3):
                            rate = math.remainder(b[i] - a[i], 360.) / (2 * half)
                            assert math.isclose(pv[i + 3], rate, rel_tol=0., abs_tol=5e-10 if i < 2 else 1e-14), (tt, body, flags, i, pv, rate)


def test_stored_lunar_tier_seams(tmp_path):
    import pytest
    from data_paths import DATA_ROOT, LEB_HASHES, probe_environment
    directory = tmp_path / 'leb'
    directory.mkdir()
    for tier in ('base', 'medium'):
        for part in ('core', 'apogee'):
            source = DATA_ROOT / 'leb' / f'{tier}_{part}.leb2'
            if not source.is_file():
                pytest.skip(f'requires {source.name}')
            target = directory / source.name
            shutil.copyfile(source, target)
            with target.open('rb') as stream:
                assert hashlib.file_digest(stream, 'sha256').hexdigest() == LEB_HASHES[tier][part]
    for reader in ('indexed', 'owned'):
        env = probe_environment(tmp_path, LIBEPHEMERIS_LEB_READER=reader)
        subprocess.run([sys.executable, '-I', str(Path(__file__).resolve()), 'tiers'], env=env, check=True)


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
    from data_paths import DATA_ROOT, probe_environment
    if not all((DATA_ROOT / kernel).is_file() for kernel in ('de440s.bsp', 'de440.bsp')):
        pytest.skip('requires DE440s and DE440')
    env = probe_environment(DATA_ROOT)
    subprocess.run([sys.executable, '-I', str(Path(__file__).resolve())], env=env, check=True)


if __name__ == '__main__':
    if len(sys.argv) == 1:
        native_edges()
    elif sys.argv[1] == 'tiers':
        tier_seams()
    else:
        probe(sys.argv[1])
