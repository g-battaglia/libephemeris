"""Mutation controls for the same-platform apparent-rotation replay."""
from pathlib import Path

import pytest


@pytest.fixture
def replay(monkeypatch):
    monkeypatch.syspath_prepend(str(Path(__file__).resolve().parents[1] / 'bench'))
    import check_apparent_rotation
    return check_apparent_rotation


def test_unchanged_slots_are_bitwise_and_keep_the_same_type(replay):
    old = [1, [1.0, -0.0], 'O']
    assert replay.check('houses', old, old, (1, (1., -0.), 'O')) == 0
    for changed in [(True, (1., -0.), 'O'), (1, (1., 0.), 'O'),
                    (1, (1., -0.), 'P'), (1, [1., -0.], 'O')]:
        with pytest.raises(ValueError):
            replay.check('houses', old, old, changed)
    with pytest.raises(ValueError, match='nonfinite'):
        replay.check('sidtime', float('nan'), float('nan'), float('nan'))


def test_shift_must_have_predicted_sign_and_event_time(replay):
    before, after = 8.5, 8.5 + 2e-8
    assert replay.check('sidtime', before, after, after) == 1
    for wrong in [before, before - 2e-8, float('inf')]:
        with pytest.raises(ValueError):
            replay.check('sidtime', before, after, wrong)
    jd = 2451545.
    import math
    with pytest.raises(ValueError):
        replay.check('rise_trans', jd, math.nextafter(jd, math.inf), jd, (1, 0))


def test_hour_angle_rotation_sign_and_unit(replay):
    erfa = pytest.importorskip('erfa')
    import math
    from horizon_rotation import rotate_horizon

    class Library:
        @staticmethod
        def deltat(_):
            return 64 / 86400

        @staticmethod
        def refrac_extended(true_alt, *_):
            return [true_alt]

    # On the equator, a zero-declination star due west descends by exactly
    # the added hour angle. Unrelated disk geometry must remain unchanged.
    ut = 2451545.25
    tt = ut + Library.deltat(ut)
    correction = math.degrees(erfa.eect00(2451545., tt - 2451545.))
    assert abs(correction) > 1e-10
    attr = (1., .5, .25, -5., 90., 45., 45., 99.)
    result = rotate_horizon(Library, attr, [0., 0., 0.], ut)
    assert result[:4] == attr[:4] and result[7:] == attr[7:]
    assert abs(result[4]-90.) < 1e-12
    assert all(abs(result[i]-(45.-correction)) < 1e-12 for i in [5, 6])
