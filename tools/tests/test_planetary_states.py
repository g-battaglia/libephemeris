"""Analytic unit and mutation controls for the geocentric comparison."""
from pathlib import Path

import numpy as np
import pytest


@pytest.fixture
def reference(monkeypatch):
    monkeypatch.syspath_prepend(str(Path(__file__).resolve().parents[1] / 'bench'))
    import planetary_states
    return planetary_states


def test_spk2_derivative_is_already_per_day(reference):
    class Segment:
        data_type = 2
        def compute_and_differentiate(self, jd, fraction):
            np.testing.assert_array_equal(jd, [2451545.]*2)
            np.testing.assert_array_equal(fraction, [0., 1e-12])
            velocity = np.arange(6.).reshape(3, 2)
            return 7*velocity, velocity

    state = reference.spk_state(Segment(), np.full(2, 2451545.), np.array([0., 1e-12]))
    np.testing.assert_array_equal(state, [[0, 14, 28, 0, 2, 4], [7, 21, 35, 1, 3, 5]])


def test_spk3_uses_the_stored_velocity_not_its_derivative(reference):
    class Segment:
        data_type = 3
        def compute(self, jd, fraction):
            return np.array([[1., 2., 3., 1/86400., 2/86400., 3/86400.]]).T

    state = reference.spk_state(Segment(), np.array([2451545.]), np.array([0.]))
    np.testing.assert_array_equal(state, [[1., 2., 3., 1., 2., 3.]])
    with pytest.raises(ValueError, match='invalid orbital reference'):
        reference.spk_state(Segment(), np.array([2451545., 2451546.]), np.zeros(2))
    with pytest.raises(ValueError, match='unsupported'):
        reference.spk_state(type('Absent', (), {'data_type': 21})(), np.ones(2), np.zeros(2))


def test_report_distinguishes_signed_bias_norm_and_worst_epoch(reference):
    actual = np.array([[-3., 4., 0., 0., 0., 2.], [1., 0., 0., 0., 0., -3.]])
    report = reference.residuals(actual, np.zeros_like(actual), np.array([1., 2.]))
    assert report['position_km']['max'] == 5.
    assert report['position_km']['mean_xyz'] == [-1., 2., 0.]
    assert report['velocity_km_per_tt_day']['worst_jd'] == 2.
    assert reference.state_digest(np.array([-0.])) != reference.state_digest(np.array([0.]))
    assert reference.state_digest(actual.astype('>f8')) == reference.state_digest(actual)


def test_availability_check_rejects_leaked_offsets_and_incomplete_pairs(reference):
    from copy import deepcopy
    from center_availability import compare

    present = dict(mode='skyfield', count=10000, seed=7, requested_flags=10, hashes={},
                   versions=[], extension_sha256='a'*64, center_file=True, rows=[])
    for body in range(10):
        for covered in ((None,) if body < 5 else (True, False)):
            present['rows'].append(dict(body=body, center_covered=covered,
                                        count=10000 if body < 5 else 5000,
                                        state_sha256='0'*64))
    absent = deepcopy(present)
    absent['center_file'] = False
    for row in absent['rows']:
        if row['center_covered']:
            row['state_sha256'] = '1'*64
    assert compare(present, absent)['states_per_configuration'] == 100000
    absent['rows'][0]['state_sha256'] = '1'*64
    with pytest.raises(ValueError, match='response'):
        compare(present, absent)
    absent['rows'][0]['state_sha256'] = '0'*64
    absent['rows'].pop()
    with pytest.raises(ValueError):
        compare(present, absent)
