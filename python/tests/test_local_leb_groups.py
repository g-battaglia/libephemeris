"""Offline admission/regression checks for separately constructed local groups.

Set LIBEPHEMERIS_TEST_LOCAL_GROUPS to a directory containing the staged
base_v4_node_c1_v1 and extended_v4_node_c1_belt_v1 directories. The generated
assets are optional test inputs, never downloaded by this suite.
"""
import hashlib
import json
import math
import os
from pathlib import Path
import shutil
import subprocess
import sys

import pytest


def probe(directory, tier, kind):
    import libephemeris as eph

    eph.set_network_policy('sealed')
    eph.set_auto_spk_download(False)
    eph.set_iers_delta_t_enabled(False)
    eph.set_precision_tier(tier)
    eph.set_calc_mode('leb')
    prefix = directory.name
    primary = directory/f'{prefix}_core.leb2'
    if kind == 'member':
        primary = directory/f'{prefix}_node.leb2'
    eph.set_leb_file(str(primary))
    if kind != 'valid':
        try:
            eph.calc(2451545., eph.TRUE_NODE, eph.FLG_SPEED)
        except eph.Error:
            return
        raise AssertionError('incomplete or incompatible local group was served')

    inventory = eph.get_leb_inventory()
    assert inventory['ready'] and len(inventory['files']) == 5
    assert all(row['reviewed'] for row in inventory['files'])
    # Check the true frame and tangent, including nutation in both axes.
    eph.set_topo(12.5, 41.9, 50.)
    epochs = [2451545., 2455000.3]
    if tier == 'base':
        epochs.extend((2396757.51, 2506332.49))
    for tt in epochs:
        mean = eph.calc(tt, eph.TRUE_NODE, eph.FLG_NONUT)[0]
        true = eph.calc(tt, eph.TRUE_NODE, 0)[0]
        nutation = eph.calc(tt, eph.ECL_NUT, 0)[0][2]
        assert abs(math.remainder(true[0] - mean[0] - nutation, 360.))*3600 < .001
        for frame in (0, eph.FLG_EQUATORIAL, eph.FLG_J2000, eph.FLG_SIDEREAL,
                      eph.FLG_TOPOCTR | eph.FLG_EQUATORIAL):
            pv = eph.calc(tt, eph.TRUE_NODE, frame | eph.FLG_SPEED)[0]
            h = 1/1024
            a,b,c,d = [eph.calc(tt+i*h, eph.TRUE_NODE, frame)[0] for i in (-2,-1,1,2)]
            for i in (0,1,2):
                delta = lambda x,y: math.remainder(x[i]-y[i],360) if i==0 else x[i]-y[i]
                rate = (8*delta(c,b)-delta(d,a))/(12*h)
                assert abs(rate-pv[3+i]) < (6e-5/3600 if i<2 else 1e-10), (tt,frame,i,pv,rate)
    # Explicit C1 selection uses the configured TT in both entry points.
    # An admitted UT1 scalar must not substitute a legacy geometric node
    # once its actual TT lies outside the authenticated overlay.
    if tier == 'base':
        previous_delta = eph.get_delta_t_userdef()
        previous_strict = eph.get_strict_precision()
        try:
            eph.set_delta_t_userdef(.003)
            eph.set_strict_precision(True)
            flags = eph.FLG_SWIEPH | eph.FLG_SPEED | eph.FLG_NONUT
            for ut in (2506332.496, 2506332.498):
                tt = ut + .003
                if tt <= 2506332.5:
                    assert eph.calc_ut(ut, eph.TRUE_NODE, flags) == eph.calc(tt, eph.TRUE_NODE, flags)
                else:
                    for calc, epoch in ((eph.calc_ut, ut), (eph.calc, tt)):
                        with pytest.raises(eph.EphemerisRangeError):
                            calc(epoch, eph.TRUE_NODE, flags)
        finally:
            eph.set_delta_t_userdef(previous_delta)
            eph.set_strict_precision(previous_strict)
    ctx = eph.EphemerisContext(ephe_path=str(directory))
    ctx.set_leb_file(str(primary))
    flags = eph.FLG_SPEED | eph.FLG_NONUT
    for mode in ('leb', 'auto'):
        eph.set_calc_mode(mode)
        for tt in (2451545., 2462224.2879203795, 2467981.507718939):
            coverage = eph.get_body_coverage(eph.TRUE_NODE, tt)
            assert coverage.reviewed and coverage.contains(tt)
            assert Path(coverage.data_file).resolve() == (directory/f'{prefix}_node.leb2').resolve()
            token = eph.start_tracing()
            try:
                state, returned = eph.calc(tt, eph.TRUE_NODE, flags)
                assert eph.get_trace_results().get(eph.TRUE_NODE) == 'LEB'
                assert returned & flags == flags
                assert all(map(math.isfinite, state))
                assert ctx.calc(tt, eph.TRUE_NODE, flags) == (state, returned)
                assert eph.calc(tt, eph.TRUE_NODE, flags & ~eph.FLG_SPEED)[0][:3] == state[:3]
            finally:
                token.reset()
    if tier == 'extended':
        eph.set_calc_mode('leb')
        node_domain = (-3100015.4999999995, 8000016.499999995)
        for endpoint, direction in zip(node_domain, (-math.inf, math.inf)):
            rec = eph.get_body_coverage(eph.TRUE_NODE, endpoint)
            assert rec.reviewed and (rec.jd_start, rec.jd_end) == node_domain
            assert rec.contains(endpoint)
            outside = math.nextafter(endpoint, direction)
            rec = eph.get_body_coverage(eph.TRUE_NODE, outside)
            assert (rec.jd_start, rec.jd_end) == node_domain and not rec.contains(outside)
            assert rec.data_file is None and rec.group is None
            with pytest.raises(eph.Error):
                eph.calc(outside, eph.TRUE_NODE, flags)
        nan_coverage = eph.get_body_coverage(eph.TRUE_NODE, math.nan)
        assert (nan_coverage.jd_start, nan_coverage.jd_end) == node_domain
        assert not nan_coverage.contains(math.nan)
        assert nan_coverage.data_file is None and nan_coverage.group is None
        for body in (eph.CERES, eph.PALLAS, eph.JUNO, eph.VESTA):
            coverage = eph.get_body_coverage(body, 1721424.5)
            assert coverage.contains(1721424.5) and coverage.reviewed
            assert coverage.jd_end == 2817154.5
        chiron = eph.get_body_coverage(eph.CHIRON, 2451545.)
        assert (chiron.jd_start, chiron.jd_end) == (2305447.5, 2634166.5)
        for strict in (False, True):
            eph.set_strict_precision(strict)
            tt = 2451545.
            target = (eph.calc(tt, eph.CERES, eph.FLG_HELCTR)[0][0]+1.) % 360.
            crossing = eph.helio_cross(eph.CERES, target, tt)
            assert abs(math.remainder(eph.calc(crossing, eph.CERES, eph.FLG_HELCTR)[0][0]-target, 360.)) < .001/3600
            tt = 2817153.5
            target = (eph.calc(tt, eph.CERES, eph.FLG_HELCTR)[0][0]+1.) % 360.
            for body in (eph.CERES, 10001):
                with pytest.raises(eph.Error):
                    eph.helio_cross(body, target, tt)
                # The real crossing is just inside the upper endpoint.
                for expected in (2817154.0, 2817154.5):
                    inside = eph.calc(expected, body, eph.FLG_HELCTR | eph.FLG_SPEED)[0][0]
                    found = eph.helio_cross(body, inside, tt)
                    assert abs(found - expected) < 1e-5
                    assert abs(math.remainder(eph.calc(found, body, eph.FLG_HELCTR)[0][0] - inside, 360)) < .001/3600
            # Both time scales and directions must return actual stored
            # events rather than a nearby fallback trajectory's crossing.
            def ut_from_tt(tt):
                ut = tt
                for _ in range(12):
                    ut = tt - eph.deltat(ut)
                return ut
            for body in (eph.CERES, 10001):
                for target_tt, start_tt in ((2817154., 2817153.5), (1721426., 1721428.), (1721524.5, 1721424.51)):
                    for calc, cross, convert in ((eph.calc, eph.helio_cross, float),
                                                 (eph.calc_ut, eph.helio_cross_ut, ut_from_tt)):
                        expected, start = convert(target_tt), convert(start_tt)
                        target = calc(expected, body, eph.FLG_HELCTR)[0][0]
                        token = eph.start_tracing()
                        try:
                            found = cross(body, target, start, backwards=expected < start)
                            assert abs(found - expected) < 1e-5
                            assert eph.get_trace_results().get(body) == 'LEB'
                            assert abs(math.remainder(calc(found, body, eph.FLG_HELCTR)[0][0] - target, 360)) < .001/3600
                        finally:
                            token.reset()
        # An explicit remote route must not consume the retained local group.
        eph.set_calc_mode('horizons')
        for primary_selection in (str(primary), None):
            eph.set_leb_file(primary_selection)
            with pytest.raises(eph.NetworkSealedError):
                eph.helio_cross(eph.CERES, 331., 2451545.)


def test_legacy_belt_crossing_does_not_substitute_keplerian_root():
    from data_paths import DATA_ROOT, probe_environment
    primary = DATA_ROOT / 'leb/base_core.leb2'
    companion = DATA_ROOT / 'leb/base_asteroids.leb2'
    if not primary.is_file() or not companion.is_file():
        pytest.skip('requires the released base core and asteroid companion')
    script = '''
import libephemeris as e, sys, math
e.set_network_policy('sealed')
e.set_auto_spk_download(False)
e.set_calc_mode('leb')
e.set_precision_tier('base')
e.set_leb_file(sys.argv[1])
e.set_strict_precision(False)
lo=e.get_body_coverage(e.CERES).jd_start
for body in (e.CERES, 10001, 10010):
    token = e.start_tracing()
    try:
        event = e.helio_cross(body, 0., lo)
        assert event >= lo
        assert e.get_trace_results()[body] == 'LEB'
        assert abs(math.remainder(e.calc(event, body, e.FLG_HELCTR)[0][0], 360.)) < .001/3600
    finally:
        token.reset()
for body in (e.CERES, 10001):
    try:
        e.helio_cross(body, 311.437, lo+3, backwards=True)
    except e.EphemerisRangeError:
        continue
    raise AssertionError('a Keplerian fallback must not supply a stored-domain event')
'''
    env = probe_environment(DATA_ROOT)
    subprocess.run([sys.executable, '-I', '-c', script, str(primary)], env=env, check=True)


@pytest.mark.parametrize('mode', ['leb', 'auto'])
@pytest.mark.parametrize('name', ['base_v4_node_c1_v1_core.leb2',
                                  'BASE_V4_NODE_C1_V1_CORE.LEB2',
                                  'base_v4_node_c1_v1_node.leb2'])
def test_invalid_explicit_group_is_not_partially_served(tmp_path, mode, name):
    from data_paths import DATA_ROOT, probe_environment
    # No generated fixture required: a recognised name alone grants no trust.
    # Even when the primary cannot be opened, inventory remains diagnostic.
    if mode == 'auto':
        kernel = DATA_ROOT / 'de440.bsp'
        if kernel.is_file():
            shutil.copyfile(kernel, tmp_path/'de440.bsp')
    primary = tmp_path / name
    primary.write_bytes(b'not an authenticated LEB image')
    script = '''
import libephemeris as e, sys
e.set_network_policy('sealed')
e.set_auto_spk_download(False)
e.set_calc_mode(sys.argv[2])
e.set_precision_tier('base')
e.set_leb_file(sys.argv[1])
inventory = e.get_leb_inventory()
assert not inventory['ready'] and inventory['error'] and not inventory['files'], inventory
try:
    e.calc(2451545., e.TRUE_NODE, e.FLG_SPEED)
except e.Error:
    pass
else:
    raise AssertionError('invalid group produced a position')
'''
    env = probe_environment(tmp_path)
    subprocess.run([sys.executable, '-I', '-c', script, str(primary), mode], env=env, check=True)


@pytest.mark.parametrize('reader', ['owned', 'indexed'])
def test_released_inventory_rejects_untrusted_group_and_recovers(tmp_path, reader):
    """Exercise the shipping data and admission rules without a research fit."""
    from data_paths import DATA_ROOT, LEB_HASHES, run_isolated

    prefix = 'base_v4_node_c1_v1'
    for part, digest in LEB_HASHES['base'].items():
        source = DATA_ROOT / 'leb' / f'base_{part}.leb2'
        if not source.is_file():
            pytest.skip(f'requires released {source.name}')
        target = tmp_path / source.name
        shutil.copyfile(source, target)
        with target.open('rb') as stream:
            assert hashlib.file_digest(stream, 'sha256').hexdigest() == digest
        shutil.copyfile(target, tmp_path / f'{prefix}_{part}.leb2')

    # A parseable image of the right size is not an authenticated overlay.
    # Pad only a private copy. The registered SHA-256 must still be checked.
    registry = Path(__file__).resolve().parents[2] / 'core/data/leb2/local-groups-v1.json'
    size = json.loads(registry.read_text())['nodes']['base']['bytes']
    impostor = tmp_path / 'impostor.leb2'
    shutil.copyfile(tmp_path / 'base_asteroids.leb2', impostor)
    assert impostor.stat().st_size < size
    with impostor.open('ab') as stream:
        stream.truncate(size)

    run_isolated(tmp_path, '''
        import os
        from pathlib import Path
        primary = Path('base_v4_node_c1_v1_core.leb2').resolve()
        member = primary.with_name('base_v4_node_c1_v1_node.leb2')
        published = Path('base_core.leb2').resolve()
        e.set_precision_tier('base')
        e.set_leb_file(str(published))
        e.set_calc_mode('leb')
        reference = e.calc(2451545., e.TRUE_NODE, e.FLG_SPEED)
        assert e.get_leb_reader().indexed == (os.environ['LIBEPHEMERIS_LEB_READER'] == 'indexed')

        def refuse(path, error, diagnostic):
            e.set_leb_file(str(path))
            inventory = e.get_leb_inventory()
            assert not inventory['ready'] and not inventory['files'], inventory
            assert diagnostic in inventory['error'], inventory
            try:
                e.calc(2451545., e.TRUE_NODE, e.FLG_SPEED)
            except error as exc:
                assert diagnostic in str(exc), exc
            else:
                raise AssertionError('untrusted group produced a position')

        for mode in ('leb', 'auto'):
            e.set_calc_mode(mode)
            refuse(primary, e.DataNotFoundError, 'LEB file not found')
        Path('impostor.leb2').rename(member)
        for mode in ('leb', 'auto'):
            e.set_calc_mode(mode)
            refuse(member, e.ConfigurationError, 'local_leb_group_primary')
            e.set_precision_tier('medium')
            refuse(primary, e.ConfigurationError, 'local_leb_group_primary')
            e.set_precision_tier('base')
            refuse(primary, e.DataNotFoundError, 'SHA-256 mismatch')
            e.set_leb_file(str(published))
            inventory = e.get_leb_inventory()
            assert inventory['ready'] and len(inventory['files']) == 4
            assert all(row['reviewed'] for row in inventory['files'])
            assert e.calc(2451545., e.TRUE_NODE, e.FLG_SPEED) == reference
    ''', LIBEPHEMERIS_LEB_READER=reader)


def fixture_root(group):
    root = os.environ.get('LIBEPHEMERIS_TEST_LOCAL_GROUPS')
    if not root or not (Path(root)/group).is_dir():
        pytest.skip(f'optional staged local group unavailable: {group}')
    return Path(root)/group


def run_probe(directory, tier, mode, kind):
    from data_paths import probe_environment
    env = probe_environment(directory, LIBEPHEMERIS_LEB_READER=mode,
                            LIBEPHEMERIS_NETWORK_POLICY='sealed', LIBEPHEMERIS_AUTO_SPK_DOWNLOAD='false')
    subprocess.run([sys.executable, '-I', str(Path(__file__).resolve()), str(directory), tier, kind],
                   env=env, check=True)


@pytest.mark.parametrize('mode', ['owned', 'indexed'])
@pytest.mark.parametrize('tier,group', [('base','base_v4_node_c1_v1'), ('extended','extended_v4_node_c1_belt_v1')])
def test_local_group_serving(mode, tier, group):
    run_probe(fixture_root(group), tier, mode, 'valid')


@pytest.mark.parametrize('mode', ['owned', 'indexed'])
def test_local_group_missing_corrupt_or_wrong_primary(tmp_path, mode):
    source = fixture_root('base_v4_node_c1_v1')
    private = tmp_path/source.name
    shutil.copytree(source, private)
    member = private/f'{source.name}_node.leb2'
    pin = hashlib.sha256(member.read_bytes()).hexdigest()
    run_probe(private, 'base', mode, 'member')
    run_probe(private, 'medium', mode, 'wrong-tier')
    member.unlink()
    run_probe(private, 'base', mode, 'missing')
    shutil.copyfile(source/member.name, member)
    assert hashlib.sha256(member.read_bytes()).hexdigest() == pin
    # Alter a private image without disturbing the original group or naming.
    with member.open('r+b') as stream:
        stream.seek(-1, 2)
        value = stream.read(1)
        stream.seek(-1, 2)
        stream.write(bytes([value[0] ^ 1]))
    run_probe(private, 'base', mode, 'corrupt')


if __name__ == '__main__':
    probe(Path(sys.argv[1]), sys.argv[2], sys.argv[3])
