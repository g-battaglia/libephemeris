"""A station census must not lose roots, merge reversals or hide zero plateaus."""
from pathlib import Path

import numpy as np
import pytest


@pytest.fixture
def stations(monkeypatch):
    monkeypatch.syspath_prepend(str(Path(__file__).resolve().parents[1] / 'bench'))
    import node_stations
    return node_stations


def test_refinement_rejects_an_extra_pair(stations):
    times = np.arange(5.)
    with pytest.raises(ValueError, match='refined'):
        stations.nested_brackets(times, np.array([1., -1., 1., 1., 1.]))
    with pytest.raises(ValueError, match='ambiguous'):
        stations.brackets(times, np.array([1., 0., -1., -1., -1.]))


def test_positive_and_negative_station_directions_and_zero_plateau(stations):
    times = np.arange(5.)
    roots, direction, width, counts = stations.census(times, lambda x: (x-.75)*(x-3.25))
    assert counts['1.0'] == counts['2.0'] == 2
    np.testing.assert_array_equal(direction, [False, True])
    np.testing.assert_allclose(roots, [.75, 3.25], atol=1e-7, rtol=0)
    assert (width < .02).all()
    for sign in (-1, 1):
        def flat(x):
            return sign*np.where(x < .4, -1., np.where(x > .6, 1., 0.))
        roots, width = stations.bisect(flat, np.array([0.]), np.array([1.]),
                                       np.array([sign == 1]))
        assert abs(roots[0]-.5) < 1e-7
        assert abs(width[0]-.2*86400) < .02
