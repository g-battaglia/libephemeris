"""Negative controls for exact local-group scope qualification."""
import gzip
import json
from pathlib import Path
import sys
import pytest

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / 'bench'))
from bitdiff import encode
from compare_local_group_profiles import compare, expected_group


@pytest.fixture(autouse=True)
def tiny_requests(monkeypatch):
    # Keep wire-format and provider probes independent from the 350k profile.
    def expected(header):
        return iter([['leb', 'extended', i, 'calc', encode((2451545., body, 256))]
                     for i, body in enumerate(header['input_spec']['bodies'])])
    monkeypatch.setattr('compare_local_group_profiles.expected_requests', expected)


def captures(directory, *, change_body=17, alias_delta=0, changed_flag=False):
    paths = []
    for role in ('old', 'new'):
        primary, members, owners = expected_group('extended', node=role == 'new' and change_body == 11,
                                                   belt=role == 'new' and change_body != 11)
        inventory = {'ready': True, 'precision_tier': 'extended', 'mode': 'leb',
                     'network_policy_effective': 'sealed', 'files': [
                         {'name': name, 'path': name, 'reviewed': True, 'size_bytes': size,
                          'bodies': [{'body_id': int(body), 'jd_start': bounds[0], 'jd_end': bounds[1]}
                                     for body, bounds in ranges.items()]}
                         for name, (size, ranges) in members.items()]}
        header = {'tier': 'extended', 'mode': 'leb', 'reader': 'indexed', 'primary': primary,
                  'inventory': inventory, 'owners': owners,
                  'input_spec': {'bodies': [change_body, 10001], 'expected_count': 2, 'matrix': [['leb', 'extended']]},
                  'source_sha256': 'a'*64,
                  'build': dict(leb_reader='indexed', wheel={'sha256': 'test'}, extension_sha256='test',
                                platform='test', machine='test', python='test')}
        path = directory / f'{role}.jsonl.gz'
        paths.append(path)
        with gzip.open(path, 'wt') as stream:
            stream.write(json.dumps(header) + '\n')
            for i, body in enumerate((change_body, 10001)):
                shift = 1.0 if role == 'new' else 0.0
                value = (10.0 + shift + (alias_delta if role == 'new' and body == 10001 else 0), 0., 1., 0., 0., 0.)
                flags = 256 + (2 if changed_flag and role == 'new' else 0)
                result = {'value': encode((value, flags)), 'warnings': []}
                row = ['leb', 'extended', i, 'calc', encode((2451545., body, 256)), result, {str(body): 'LEB'}]
                stream.write(json.dumps(row) + '\n')
            stream.write(json.dumps({'count': 2}) + '\n')
    return paths


def test_same_legacy_capture_cannot_qualify_expanded_group(tmp_path):
    old, _ = captures(tmp_path)
    with pytest.raises(ValueError, match='primary'):
        compare(old, old, node=False, belt=True)


@pytest.mark.parametrize('mutation', ['inventory', 'owner', 'size', 'range'])
def test_candidate_header_must_prove_pinned_group(tmp_path, mutation):
    old, new = captures(tmp_path)
    with gzip.open(new, 'rt') as stream:
        header = json.loads(next(stream)); rows = stream.readlines()
    if mutation == 'inventory':
        header['inventory']['files'][0]['reviewed'] = False
    elif mutation == 'owner':
        header['owners']['17']['name'] = 'extended_asteroids.leb2'
    elif mutation == 'size':
        header['inventory']['files'][0]['size_bytes'] += 1
    else:
        header['inventory']['files'][0]['bodies'][0]['jd_start'] += 1
    with gzip.open(new, 'wt') as stream:
        stream.write(json.dumps(header) + '\n'); stream.writelines(rows)
    with pytest.raises(ValueError):
        compare(old, new, node=False, belt=True)


def test_ceres_alias_must_match(tmp_path):
    old, new = captures(tmp_path)
    assert not compare(old, new, node=False, belt=True)['failures']


def test_changed_alias_is_rejected(tmp_path):
    old, new = captures(tmp_path, alias_delta=.00001)
    assert compare(old, new, node=False, belt=True)['failures']


def test_unchanged_alias_is_checked_before_equal_row_shortcut(tmp_path):
    old, new = captures(tmp_path, alias_delta=-1.0)
    assert compare(old, new, node=False, belt=True)['failures']


def test_success_to_error_is_rejected(tmp_path):
    old, new = captures(tmp_path)
    with gzip.open(new, 'rt') as stream:
        lines = stream.readlines()
    row = json.loads(lines[1])
    row[5] = {'error': 'unexpected', 'warnings': []}
    lines[1] = json.dumps(row) + '\n'
    with gzip.open(new, 'wt') as stream:
        stream.writelines(lines)
    assert compare(old, new, node=False, belt=True)['failures']


def test_unrelated_body_is_rejected(tmp_path):
    old, new = captures(tmp_path, change_body=15)
    assert compare(old, new, node=False, belt=True)['failures']


@pytest.mark.parametrize('change', ['source', 'added', 'removed'])
def test_unrelated_provider_transition_is_rejected(tmp_path, change):
    old, new = captures(tmp_path)
    # Keep the requested Ceres provider LEB; only an auxiliary body's
    # trace changes. Numerical changes close to the overlay are no excuse.
    for path, role in ((old, 'old'), (new, 'new')):
        with gzip.open(path, 'rt') as stream:
            lines = stream.readlines()
        row = json.loads(lines[1])
        if change != 'added' or role == 'new':
            row[6]['1'] = 'Analytical' if role == 'new' and change == 'source' else 'LEB'
        if change == 'removed' and role == 'new':
            del row[6]['1']
        lines[1] = json.dumps(row) + '\n'
        with gzip.open(path, 'wt') as stream:
            stream.writelines(lines)
    assert compare(old, new, node=False, belt=True)['failures']


def test_node_trace_only_change_is_rejected(tmp_path):
    old, new = captures(tmp_path, change_body=11)
    with gzip.open(old, 'rt') as stream:
        _, first, _, _ = map(json.loads, stream)
    for path, moon_source in ((old, 'LEB'), (new, 'Analytical')):
        with gzip.open(path, 'rt') as stream:
            header = json.loads(next(stream))
        header['input_spec']['bodies'] = [11]
        first[6] = {'11': 'LEB', '1': moon_source}
        with gzip.open(path, 'wt') as stream:
            stream.write('\n'.join(map(json.dumps, (header, first, {'count': 1}))) + '\n')
    receipt = compare(old, new, node=True, belt=False)
    assert receipt['changes'] == 1
    assert receipt['failures'][0]['reason'] == 'unexpected provider transition'


@pytest.mark.parametrize('source, accepted', [('Keplerian', True), ('Analytical', False)])
def test_only_declared_requested_body_transition_is_allowed(tmp_path, source, accepted):
    old, new = captures(tmp_path)
    with gzip.open(old, 'rt') as stream:
        header, *rows, trailer = map(json.loads, stream)
    for row in rows:
        row[6] = {str(row[4]['tuple'][1]): source}
    with gzip.open(old, 'wt') as stream:
        stream.write('\n'.join(map(json.dumps, (header, *rows, trailer))) + '\n')
    assert (not compare(old, new, node=False, belt=True)['failures']) == accepted


def test_flag_change_is_rejected(tmp_path):
    old, new = captures(tmp_path, changed_flag=True)
    assert compare(old, new, node=False, belt=True)['failures']


@pytest.mark.parametrize('keep_trailer', [False, True])
def test_truncated_equal_captures_are_rejected(tmp_path, keep_trailer):
    old, new = captures(tmp_path)
    for path in (old, new):
        with gzip.open(path, 'rt') as stream:
            header, first, _, trailer = stream.readlines()
        with gzip.open(path, 'wt') as stream:
            stream.write(header + first)
            if keep_trailer:
                stream.write(json.dumps({'count': 1}) + '\n')
    with pytest.raises(ValueError):
        compare(old, new, node=False, belt=True)


@pytest.mark.parametrize('size', [0, 1])
def test_self_consistent_short_profile_fails(tmp_path, monkeypatch, size):
    monkeypatch.undo()  # exercise the production generator
    from bitdiff import SEED
    old, new = captures(tmp_path)
    for path in (old, new):
        with gzip.open(path, 'rt') as stream:
            header, *rows = map(json.loads, stream)
        header['input_spec'].update(profile='leb-extended-indexed', seed=SEED, expected_count=size, iers=None)
        header['source_build'] = dict(leb_reader='indexed', shared_leb_medium=False, apfs_leb_medium=False)
        with gzip.open(path, 'wt') as stream:
            stream.write('\n'.join(map(json.dumps, [header, *rows[:size], {'count': size}])) + '\n')
    with pytest.raises(ValueError, match='profile matrix'):
        compare(old, new, node=False, belt=True)


@pytest.mark.parametrize('mutation', ['nan', 'container', 'flags', 'params'])
def test_invalid_even_when_equal(tmp_path, mutation):
    old, new = captures(tmp_path)
    for path in (old, new):
        with gzip.open(path, 'rt') as stream:
            header, row, *tail = map(json.loads, stream)
        value = row[5]['value']['tuple']
        if mutation == 'nan':
            value[0]['tuple'][0] = encode(float('nan'))
        elif mutation == 'container':
            value[0] = {'list': value[0]['tuple']}
        elif mutation == 'flags':
            value[1] = encode(256.)
        else:
            row[4] = encode((2451546., 17, 256))
        with gzip.open(path, 'wt') as stream:
            stream.write('\n'.join(map(json.dumps, [header, row, *tail])) + '\n')
    with pytest.raises(ValueError):
        compare(old, new, node=False, belt=True)


@pytest.mark.parametrize('body', [11, 17])
def test_replay_checks_positions_even_without_speed(body):
    from capture_local_group_profile import check_changed_rows
    args = (2451545., body, 0)
    request = ['leb', 'base', 0, 'calc', encode(args)]
    trace = {str(body): 'LEB'}

    def state(lon):
        return {'value': encode(((lon, 0., 1., 0., 0., 0.), 0)), 'warnings': []}

    pair = [request + [state(lon), trace] for lon in (1., 2.)]
    packet = dict(rows=[pair], count=2, changes=1, kinds={f'calc:{body}': 1},
                  failures=[], mode='leb', tier='base')
    check_changed_rows(packet, lambda *_: (state(2.), trace))
    with pytest.raises(ValueError, match='replay differs'):
        check_changed_rows(packet, lambda *_: (state(123.), trace))
    with pytest.raises(ValueError, match='incomplete'):
        check_changed_rows(dict(packet, changes=2), lambda *_: (state(2.), trace))


def test_speed3_is_never_skipped():
    from types import SimpleNamespace
    from check_local_group_rates import speed_requested
    eph = SimpleNamespace(FLG_SPEED=256, FLG_SPEED3=128)
    altered = (10., 0., .002, 1234.5, 0., 0.)
    assert speed_requested(eph, 128, altered)
    with pytest.raises(ValueError):
        speed_requested(eph, 0, altered)


def test_group_symlink_preserves_its_public_name(tmp_path, monkeypatch):
    from common import local_primary
    import os
    monkeypatch.setattr(os, 'environ', os.environ.copy())
    original = tmp_path/'base_core.leb2'
    original.touch()
    primary = tmp_path/'base_v4_node_c1_v1_core.leb2'
    primary.symlink_to(original)
    assert local_primary(primary, 'owned') == primary
    assert os.environ['LIBEPHEMERIS_LEB_READER'] == 'owned'
