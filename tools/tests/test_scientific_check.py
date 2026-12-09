"""Pure reference tests; no astronomical kernel or network is needed."""
from importlib.util import module_from_spec, spec_from_file_location
from pathlib import Path

import numpy as np
import pytest

spec = spec_from_file_location('scientific_check', Path(__file__).resolve().parents[1]
                               / 'bench/scientific_check.py')
reference = module_from_spec(spec)
spec.loader.exec_module(reference)


def test_split_polynomial_state_and_record_selection():
    # T2(x)=2x²-1; a two-day record has du/dt = 1. The second
    # record carries a different constant coefficient to expose wrong indexing.
    class Segment:
        def load_array(self):
            c = np.zeros((3, 2, 3))
            c[0, :, 2] = 1
            c[0, 1, 0] = 8
            return 2451544., 2., c
    z = np.array([2451544., 2451546.])
    pos, vel, acc = reference.orbit(Segment(), z, np.array([.5, .25]))
    np.testing.assert_array_equal(pos[:, 0], [-.5, 8.125])
    np.testing.assert_array_equal(vel[:, 0], [-2., -3.])
    np.testing.assert_array_equal(acc[:, 0], [4., 4.])
    with pytest.raises(ValueError, match='outside'):
        reference.orbit(Segment(), z-5, np.zeros(2))


def test_speed_qualification_refuses_changed_position_flags_and_unused_nan():
    s = np.array([3., 0., 1., -0.02, 0., .001])
    p = np.array([3., 0., 1., 0., 0., 0.])
    reference.check_node_states([(s, 8)], [(p, 0)], 8, 0)
    with pytest.raises(ValueError, match='flags'):
        reference.check_node_states([(s, 9)], [(p, 0)], 8, 0)
    p[1] = -0.  # numerically equal, but the position bits must not change
    with pytest.raises(ValueError, match='central'):
        reference.check_node_states([(s, 8)], [(p, 0)], 8, 0)
    s[5] = np.nan
    with pytest.raises(ValueError, match='six-component'):
        reference.check_node_states([(s, 8)], [(p, 0)], 8, 0)


def test_report_retains_the_worst_epoch_and_rejects_nonfinite():
    stats = reference.summary(np.array([-6., 1., 2.]), np.array([10., 11., 12.]))
    assert (stats['max'], stats['worst_jd'], stats['signed_mean']) == (6., 10., -1.)
    with pytest.raises(ValueError, match='nonfinite'):
        reference.summary(np.array([np.nan]), np.array([1.]))
