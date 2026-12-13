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
    receipt = replay.replay(None, iter([row, end]), iter([row, end]))
    assert receipt['failures'] == []
    assert receipt['compared_rows'] == 1
    assert receipt['baseline_reexecuted_rows'] == receipt['candidate_reexecuted_rows'] == 0
    with pytest.raises(ValueError, match='capture row'):
        replay.replay(None, iter([row, end]), iter([row + [row[-1]], end]))
    altered = row[:-1] + [{'value': encode((1., 3)), 'warnings': []}]
    assert len(replay.replay(None, iter([row, end]), iter([altered, end]))['failures']) == 1
    with pytest.raises(ValueError, match='trailer'):
        replay.replay(None, iter([row, end]), iter([row, {'count': 0}]))
    with pytest.raises(ValueError, match='identity'):
        wrong_request = row.copy()
        wrong_request[2] = 1
        replay.replay(None, iter([row, end]), iter([wrong_request, end]))


def test_release_replay_requires_candidate_archive(replay, monkeypatch, capsys):
    monkeypatch.setattr('sys.argv', ['check_rotation_capture.py', '--baseline', 'missing.gz',
                                    '--candidate', 'missing.gz', '--wheel', 'baseline.whl', '--data', '.'])
    with pytest.raises(SystemExit) as result:
        replay.main()
    assert result.value.code == 2
    assert '--candidate-wheel' in capsys.readouterr().err


def test_candidate_archive_digest_is_mandatory_and_matches(replay, tmp_path):
    archive = tmp_path / 'candidate.whl'
    archive.write_bytes(b'candidate')
    header = {'build': {'wheel': {'sha256': replay.digest(archive)}}}
    assert replay.authenticate_candidate_archive(header, archive) == replay.digest(archive)
    archive.write_bytes(b'other candidate')
    with pytest.raises(ValueError, match='candidate archive differs'):
        replay.authenticate_candidate_archive(header, archive)
    with pytest.raises(ValueError, match='candidate archive differs'):
        replay.authenticate_candidate_archive({'build': {'wheel': None}}, archive)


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


def test_stored_node_frame_delta_rejects_frozen_equator_and_range_change(replay):
    import math
    from types import SimpleNamespace
    import erfa
    import numpy as np
    tt = 2451545.
    deps_per_day = 2e-5
    def eps(t):
        year = 2000+(t-tt)/365.25
        return math.degrees(math.acos(np.dot(erfa.ltpecl(year), erfa.ltpequ(year))))
    class Published:
        TRUE_NODE, ECL_NUT = 11, -1
        FLG_SPEED, FLG_XYZ, FLG_RADIANS = 256, 4096, 8192
        FLG_J2000, FLG_NONUT, FLG_EQUATORIAL, FLG_SIDEREAL = 32, 64, 2048, 65536
        @staticmethod
        def start_tracing():
            return SimpleNamespace(reset=lambda: None)
        @staticmethod
        def get_trace_results():
            return {11: 'LEB'}
        @staticmethod
        def calc(epoch, body, flags):
            if body == 11:
                return (90., 0., .0025, 0., 0., 1e-5), flags
            deps = (epoch-tt)*deps_per_day
            return (eps(epoch)+deps, eps(epoch), 0., deps, 0., 0.), flags
    e = Published()
    flags = e.FLG_SPEED | e.FLG_EQUATORIAL
    before = (90., eps(tt), .0025, 0., 0., 1e-5)
    derivative = (eps(tt+.5)-eps(tt-.5))+deps_per_day
    good = (90., eps(tt), .0025, 0., derivative, 1e-5)
    assert replay.stored_node_frame_delta(e, e, tt, flags, before, good) < 2e-5
    for bad in (before, (*good[:4], -derivative, good[5]), (*good[:5], 2e-5)):
        with pytest.raises(ValueError, match='frame delta mismatch'):
            replay.stored_node_frame_delta(e, e, tt, flags, before, bad)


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

    receipt = result(before + delta)
    assert not receipt['failures']
    assert receipt['compared_rows'] == receipt['baseline_reexecuted_rows'] == 1
    assert receipt['candidate_reexecuted_rows'] == 0
    for invalid in (before, before - delta, before + 2*delta, before + 15*delta):
        assert len(result(invalid)['failures']) == 1
