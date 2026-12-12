"""Extended reference selection must use the actual descriptors, not a default segment."""
from pathlib import Path

import numpy as np
import pytest


def test_descriptor_seam_and_missing_coverage(monkeypatch):
    monkeypatch.syspath_prepend(str(Path(__file__).resolve().parents[1] / 'bench'))
    from historical_states import states

    class Segment:
        center, target, frame, data_type = 0, 10, 1, 2

        def __init__(self, start, stop, position):
            self.start_jd, self.end_jd, self.position = start, stop, position

        def compute_and_differentiate(self, day, fraction):
            shape = (3, len(day))
            return np.full(shape, self.position), np.full(shape, 0.5)

    class Kernel:
        segments = [Segment(0, 2, 1.), Segment(2, 4, 2.)]

    state = states(Kernel(), (0, 10), np.array([1., 2., 3.]), np.zeros(3))
    np.testing.assert_array_equal(state[:, 0], [1., 2., 2.])
    # Split epoch just before the seam must not collapse into the later segment.
    state = states(Kernel(), (0, 10), np.array([2.]), np.array([-1e-17]))
    assert state[0, 0] == 1.
    with pytest.raises(ValueError, match='incomplete'):
        states(Kernel(), (0, 10), np.array([5.]), np.zeros(1))
    Kernel.segments[1].frame = 2
    with pytest.raises(ValueError, match='ICRF'):
        states(Kernel(), (0, 10), np.array([3.]), np.zeros(1))
