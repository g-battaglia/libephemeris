"""Refuse a different orbit, epoch, frame or changed Horizons table."""
import hashlib
import json
from pathlib import Path
import struct

import pytest


def test_archived_horizons_tables(monkeypatch):
    bench = Path(__file__).resolve().parents[1] / 'bench'
    monkeypatch.syspath_prepend(str(bench))
    import main_belt_orbit_spread as check
    fixtures = bench / 'fixtures/horizons-main-belt'
    for n in check.ORBITS:
        assert len(check.parse((fixtures/f'{n}.json').read_bytes(), n)) == len(check.EPOCHS)
        assert (fixtures/f'{n}.url').read_text().strip() == check.url(n)


def test_frozen_table_checks_metadata_and_numeric_words(monkeypatch):
    monkeypatch.syspath_prepend(str(Path(__file__).resolve().parents[1] / 'bench'))
    import main_belt_orbit_spread as check
    words = struct.pack('>7d', 2451545., 1., 2., 3., 4., 5., 6.)
    monkeypatch.setattr(check, 'EPOCHS', (2451545.,))
    monkeypatch.setitem(check.ORBITS, 1, ('Ceres', 48, hashlib.sha256(words).hexdigest()))
    text = '''Target body name: 1 Ceres (A801 AA)   {source: JPL#48}
Center body name: Sun (10)   {source: DE441}
Small perturbers: Yes   {source: SB441-N16}
Output units    : KM-S
Output type     : GEOMETRIC cartesian states
Reference frame : ICRF
JDTDB, Calendar Date (TDB), X, Y, Z, VX, VY, VZ,
$$SOE
2451545., A.D. 2000-Jan-01 12:00:00.0000, 1, 2, 3, 4, 5, 6,
$$EOE'''
    def response(table):
        return json.dumps(dict(signature={'source': 'NASA/JPL Horizons API', 'version': '1.2'},
                               result=table))
    assert check.parse(response(text), 1) == [(2451545., 1., 2., 3., 4., 5., 6.)]
    for old, new in [('KM-S', 'AU-D'), ('ICRF', 'ECLIPTIC'), ('JPL#48', 'JPL#49'),
                     ('Sun (10)', 'Earth (399)'), ('2451545.', '2451544.'), ('5, 6,', '5, 7,')]:
        with pytest.raises(ValueError):
            check.parse(response(text.replace(old, new)), 1)
