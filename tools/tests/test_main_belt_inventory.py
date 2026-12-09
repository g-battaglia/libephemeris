"""Staging probes must not accept a mislabeled file or a changed rollback."""
from copy import deepcopy
from pathlib import Path

import pytest


@pytest.fixture
def check(monkeypatch):
    monkeypatch.syspath_prepend(str(Path(__file__).resolve().parents[1] / 'bench'))
    import main_belt_inventory
    return main_belt_inventory


def test_inventory_requires_reviewed_exact_paths(check, tmp_path):
    image = tmp_path/'asteroids.leb2'
    expected = {image.name: image}
    valid = dict(name=image.name, path=str(image), reviewed=True)
    check.require_reviewed([valid], expected)
    for wrong in ([], [valid, valid], [dict(valid, reviewed=False)],
                  [dict(valid, path=str(tmp_path/'other.leb2'))]):
        with pytest.raises(ValueError):
            check.require_reviewed(wrong, expected)


def test_cold_rollback_rejects_changed_control_or_false_coverage(check):
    epochs = sorted((*check.OLD, *check.EXTENDED))
    before = dict(schema=1, candidate=False, epochs=epochs, flags=7, controls=check.CONTROLS,
                  main_belt=check.MAIN_BELT, raw_matches=0,
                  inventory={check.COMPANION: 'previous'}, states={})
    for b in (*check.CONTROLS, *check.MAIN_BELT):
        before['states'][str(b)] = [None if b in check.MAIN_BELT and t not in check.OLD else 'word'
                                    for t in epochs]
    during = deepcopy(before)
    during.update(candidate=True, inventory={check.COMPANION: check.CANDIDATE})
    for b in check.MAIN_BELT:
        during['states'][str(b)] = ['new']*4
    assert check.compare(before, during, before)['restored']
    with pytest.raises(ValueError, match='rollback'):
        check.compare(before, during, dict(before, flags=9))
    during['states']['15'][0] = 'wrong'
    with pytest.raises(ValueError, match='control'):
        check.compare(before, during, before)
    during['states']['15'][0] = before['states']['15'][0]
    during['states']['17'][0] = None
    with pytest.raises(ValueError, match='stored-state'):
        check.compare(before, during, before)
