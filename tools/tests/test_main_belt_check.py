"""Do not associate numerical results with bytes replacing a source path."""
from argparse import Namespace
from pathlib import Path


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
