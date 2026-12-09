"""The review companion must preserve the released polynomial words."""
import hashlib

import numpy as np
import pytest

from tools.leb_generation import format as wire
from tools.leb_generation.main_belt_companion import checked_index, coefficients
from tools.leb_generation.writer import BodyData, write_leb2


@pytest.mark.parametrize('chunk_interval', [8., 16., 24.])
def test_qualified_coefficients_are_recovered_bit_for_bit(tmp_path, chunk_interval):
    start = 2451545.
    source = tmp_path / 'fixture.leb2'
    entry = wire.BodyEntry(15, wire.COORD_ICRS_BARY, 3, start, start + 24., 8., 2, 3, 0)
    words = np.arange(27, dtype='<f8').reshape(3, 3, 3)
    words[0, 0, 0] = -0.0
    words[2, 0, 0] = np.nextafter(0., 1.)
    header = wire.FileHeader(wire.MAGIC, wire.VERSION, 2, 1, start, start + 24., start, 0)
    write_leb2(source, [BodyData(entry, coefficients=words)], header, chunk_interval_days=chunk_interval)
    digest = hashlib.sha256(source.read_bytes()).hexdigest()
    _, (stored,) = checked_index(source, digest, {15})
    recovered = coefficients(source, stored, tmp_path)
    assert b''.join(v.tobytes() for _, v in recovered.chunks(1)) == words.tobytes()
    assert recovered.entry == entry
    with pytest.raises(ValueError, match='inventory'):
        checked_index(source, digest, {17})
    with pytest.raises(ValueError, match='digest'):
        checked_index(source, '0' * 64, {15})
