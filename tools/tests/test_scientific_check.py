"""Pure reference tests; no astronomical kernel or network is needed."""
from importlib.util import module_from_spec, spec_from_file_location
from pathlib import Path
import sys

import numpy as np
import pytest

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / 'bench'))
spec = spec_from_file_location('scientific_check', Path(__file__).resolve().parents[1]
                               / 'bench/scientific_check.py')
reference = module_from_spec(spec)
spec.loader.exec_module(reference)


def test_legacy_measurement_cannot_request_native_node_accuracy(monkeypatch, capsys):
    monkeypatch.setattr('sys.argv', ['scientific_check.py', '--data', 'unused', '--mode', 'leb',
                                    '--require-improved-node'])
    with pytest.raises(SystemExit) as exc:
        reference.main()
    assert exc.value.code == 2
    assert 'requires --mode skyfield' in capsys.readouterr().err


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


def test_node_trace_rejects_other_provider():
    class Fake:
        TRUE_NODE = 11
        class Token:
            def reset(self): pass
        def start_tracing(self): return self.Token()
        def calc(self, *args): return ([0.] * 6, 0)
        def get_trace_results(self): return {11: 'Skyfield'}
    with pytest.raises(ValueError, match='unexpected node provider'):
        reference.traced_node_calls(Fake(), [2451545.], 0, 'leb')
    assert len(reference.traced_node_calls(Fake(), [2451545.], 0, 'skyfield')) == 1


def test_sidereal_probes_detect_ignored_clock_and_angles():
    import erfa
    import math

    class SuppliedAngles:
        def __init__(self, fixed_clock=False, fixed_angles=False):
            self.fixed_clock, self.fixed_angles = fixed_clock, fixed_angles

        def set_delta_t_userdef(self, days):
            self.days = days

        def sidtime0(self, ut, eps, psi):
            tt = ut + (64./86400. if self.fixed_clock else self.days)
            if self.fixed_angles:
                eps, psi = 23.4, .001
            day = math.floor(tt)
            degrees = math.degrees(erfa.gmst06(2451545., ut-2451545., day, tt-day)
                                   + erfa.eect00(day, tt-day)) + psi*math.cos(math.radians(eps))
            return degrees/15.

    def maximum(lib):
        return max(abs(row['error_arcsec']) for row in reference.sidereal_probes(lib))

    assert maximum(SuppliedAngles()) <= .00030
    assert maximum(SuppliedAngles(fixed_clock=True)) > .00030
    assert maximum(SuppliedAngles(fixed_angles=True)) > .00030


def test_report_retains_the_worst_epoch_and_rejects_nonfinite():
    stats = reference.summary(np.array([-6., 1., 2.]), np.array([10., 11., 12.]))
    assert (stats['max'], stats['worst_jd'], stats['signed_mean']) == (6., 10., -1.)
    with pytest.raises(ValueError, match='nonfinite'):
        reference.summary(np.array([np.nan]), np.array([1.]))
