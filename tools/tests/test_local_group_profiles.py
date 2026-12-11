"""Negative controls for exact local-group scope qualification."""
import gzip
import json
from pathlib import Path
import sys
import pytest

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / 'bench'))
from bitdiff import encode
from compare_local_group_profiles import compare


def captures(directory, *, change_body=17, alias_delta=0, changed_flag=False):
    header = {'tier': 'extended', 'mode': 'leb', 'reader': 'indexed',
              'input_spec': {'expected_count': 2, 'matrix': [['leb', 'extended']]}, 'build': {'wheel': {'sha256': 'test'}}}
    paths = []
    for role in ('old', 'new'):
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
        header, first, _, _ = map(json.loads, stream)
    header['input_spec']['expected_count'] = 1
    for path, moon_source in ((old, 'LEB'), (new, 'Analytical')):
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
