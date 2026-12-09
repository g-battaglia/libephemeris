"""A field-specific replay must not excuse unrelated values or altered wire types."""
from pathlib import Path

import pytest


@pytest.fixture
def replay(monkeypatch):
    monkeypatch.syspath_prepend(str(Path(__file__).resolve().parents[1] / 'bench'))
    import check_rotation_capture
    return check_rotation_capture


def test_invariants_and_complete_trailer(replay):
    from bitdiff import encode
    row = ['leb', 'base', 0, 'calc', encode((2451545., 0, 2)),
           {'value': encode((1., 2)), 'warnings': []}]
    end = {'count': 1, 'coverage': {'leb/base/calc': 1}}
    assert replay.replay(None, iter([row, end]), iter([row, end]))['failures'] == []
    altered = row[:-1] + [{'value': encode((1., 3)), 'warnings': []}]
    assert len(replay.replay(None, iter([row, end]), iter([altered, end]))['failures']) == 1
    with pytest.raises(ValueError, match='trailer'):
        replay.replay(None, iter([row, end]), iter([row, {'count': 0}]))
    with pytest.raises(ValueError, match='identity'):
        wrong_request = row.copy()
        wrong_request[2] = 1
        replay.replay(None, iter([row, end]), iter([wrong_request, end]))


def test_profile_and_reader_mismatch_are_rejected(replay):
    import copy
    left = {'schema': 1, 'spec': {'profile': 'leb-extended-indexed', 'iers': None,
                                'matrix': [['leb', 'extended']], 'expected_count': 350000, 'seed': replay.SEED},
            'build': {'leb_reader': 'indexed', 'shared_leb_medium': False, 'apfs_leb_medium': False}}
    assert replay.profile_configuration(left, copy.deepcopy(left))[2] == 'indexed'
    right = copy.deepcopy(left)
    right['build']['leb_reader'] = 'owned'
    with pytest.raises(ValueError, match='reader'):
        replay.profile_configuration(left, right)
    wrong = copy.deepcopy(left)
    wrong['spec']['expected_count'] -= 1
    with pytest.raises(ValueError, match='matrix'):
        replay.profile_configuration(wrong, wrong)
    wrong = copy.deepcopy(left)
    wrong['build']['apfs_leb_medium'] = True
    with pytest.raises(ValueError, match='acquisition'):
        replay.profile_configuration(wrong, wrong)


def test_duplicate_request_in_both_captures_rejected(replay):
    from bitdiff import encode
    first = ['leb', 'base', 0, 'calc', encode((2451545., 0, 2))]
    second = ['leb', 'base', 1, 'calc', encode((2451546., 0, 2))]
    value = {'value': encode((1., 2)), 'warnings': []}
    duplicated = [*first[:2], 1, *first[3:], value]
    rows = [first+[value], duplicated, {'count': 2, 'coverage': {'leb/base/calc': 2}}]
    with pytest.raises(ValueError, match='canonical'):
        replay.replay(None, iter(rows), iter(rows), iter([first, second]))


def test_native_transit_is_an_exact_invariant(replay):
    from bitdiff import encode
    row = ['skyfield', 'base', 0, 'rise_trans', encode((2451545., 0, 4, [0., 0., 0.])),
           {'value': encode((0, (2451545.5,))), 'warnings': []}]
    end = {'count': 1, 'coverage': {'skyfield/base/rise_trans': 1}}
    assert not replay.replay(None, iter([row, end]), iter([row, end]))['failures']
    changed = row[:-1] + [{'value': encode((0, (2451545.500000001,))), 'warnings': []}]
    assert replay.replay(None, iter([row, end]), iter([changed, end]))['failures']
    wrong_type = row[:-1] + [{'value': encode((False, (2451545.5,))), 'warnings': []}]
    assert replay.replay(None, iter([row, end]), iter([wrong_type, end]))['failures']


def test_shape_distinguishes_scalar_types_and_container_kinds(replay):
    from bitdiff import encode
    for left, right in [((1.,), [1.]), ((1.,), (1,)), ((1,), (True,)), ((1.,), (1., 1.))]:
        assert replay.shape(encode(left)) != replay.shape(encode(right))


def test_corrected_sidereal_delta_rejects_wrong_sign_units_or_double_application(replay, monkeypatch):
    from bitdiff import encode
    t, before, delta = 2451668.5, 2., 1e-7
    args = encode((t,))
    row = ['leb', 'base', 0, 'sidtime', args, {'value': encode(before), 'warnings': []}]
    end = {'count': 1, 'coverage': {'leb/base/sidtime': 1}}
    monkeypatch.setattr(replay, 'configure', lambda *args: None)
    monkeypatch.setattr(replay, 'expected', lambda *args: before + delta)

    class Published:
        @staticmethod
        def sidtime(tt):
            assert tt == t
            return before

    def result(value):
        changed = row[:-1] + [{'value': encode(value), 'warnings': []}]
        return replay.replay(Published(), iter([row, end]), iter([changed, end]))

    assert not result(before + delta)['failures']
    for invalid in (before, before - delta, before + 2*delta, before + 15*delta):
        assert len(result(invalid)['failures']) == 1
