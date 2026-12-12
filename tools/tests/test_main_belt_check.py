"""Do not associate numerical results with bytes replacing a source path."""
from argparse import Namespace
from pathlib import Path
import json

import pytest


def test_snapshot_is_independent_of_replaced_source(monkeypatch, tmp_path):
    monkeypatch.syspath_prepend(str(Path(__file__).resolve().parents[1] / 'bench'))
    from check_main_belt import snapshot_inputs, digest
    source = tmp_path / 'candidate.leb2'
    source.write_bytes(b'qualified bytes')
    directory = tmp_path / 'staged'
    directory.mkdir()
    args = Namespace(kernel=source, asteroids=source, image=source, released_chiron=None)
    expected = digest(source)
    staged = snapshot_inputs(args, directory)
    replacement = tmp_path / 'replacement.leb2'
    replacement.write_bytes(b'different bytes')
    replacement.replace(source)
    assert digest(staged.image) == expected
    assert digest(source) != expected
    assert staged.image != args.image


@pytest.mark.parametrize('prefix', ['extended_v4_belt_v1', 'extended_v4_node_c1_belt_v1'])
def test_group_member_is_verified_and_opened_under_private_raw_label(monkeypatch, tmp_path, prefix):
    monkeypatch.syspath_prepend(str(Path(__file__).resolve().parents[1] / 'bench'))
    import check_main_belt as raw

    source = tmp_path / f'{prefix}_asteroids.leb2'
    payload = b'authenticated companion'
    source.write_bytes(payload)
    manifest = json.loads(raw.LOCAL_GROUPS.read_text())
    manifest['belt'].update(bytes=len(payload), sha256=raw.digest(source))
    pins = tmp_path / 'pins.json'
    pins.write_text(json.dumps(manifest))
    monkeypatch.setattr(raw, 'LOCAL_GROUPS', pins)
    directory = tmp_path / 'staged'
    directory.mkdir()
    args = Namespace(kernel=source, asteroids=source, image=source, released_chiron=None)
    staged = raw.snapshot_inputs(args, directory)
    assert staged.image_source_name == source.name
    assert staged.image.name == 'raw-companion.leb2'
    assert staged.image.read_bytes() == source.read_bytes() == payload

    source.write_bytes(b'X' + payload[1:])  # Same length, wrong digest.
    reject = tmp_path / 'reject'
    reject.mkdir()
    with pytest.raises(ValueError, match='companion identity mismatch'):
        raw.snapshot_inputs(args, reject)
    assert not (reject / 'image/raw-companion.leb2').exists()
