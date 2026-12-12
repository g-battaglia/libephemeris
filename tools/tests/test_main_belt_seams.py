"""Exercise both sides of noninteger TT grid joins without giant fixtures."""
from pathlib import Path

import numpy as np
import pytest


def test_seam_epochs_cover_every_adjacent_float(monkeypatch):
    monkeypatch.syspath_prepend(str(Path(__file__).resolve().parents[1] / 'bench'))
    import main_belt_seams as check
    width = (check.END-check.START)/3
    row = dict(start=check.START, stop=check.END, segments=3, step=width)
    t = check.seam_epochs(row)
    assert len(t) == 10
    for i, join in enumerate([check.START+width, check.START+2*width]):
        np.testing.assert_array_equal(t[2+3*i:5+3*i],
                                      [np.nextafter(join, -np.inf), join, np.nextafter(join, np.inf)])
    np.testing.assert_array_equal(t[[0, 1, -2, -1]], [check.START, np.nextafter(check.START, np.inf),
                                                     np.nextafter(check.END, -np.inf), check.END])
    with pytest.raises(ValueError, match='partition'):
        check.seam_epochs(dict(row, step=width*1.1))
