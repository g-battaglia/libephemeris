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


def test_uncovered_known_channel_is_distinct_from_missing(check):
    from types import SimpleNamespace
    rec = SimpleNamespace(jd_start=check.OLD[0], jd_end=check.OLD[1],
                          contains=lambda _: False, data_file=None)
    check.require_uncovered_record(rec, check.OLD, check.EXTENDED[0])
    with pytest.raises(ValueError, match='uncovered'):
        check.require_uncovered_record(None, check.OLD, check.EXTENDED[0])


def test_cold_rollback_rejects_changed_control_or_false_coverage(check):
    epochs = sorted((*check.OLD, *check.EXTENDED))
    before = dict(schema=1, candidate=False, epochs=epochs, flags=7, controls=check.CONTROLS,
                  main_belt=check.MAIN_BELT, raw_matches=0, wheel='old-wheel', extension='old-extension',
                  inventory={check.COMPANION: 'previous'}, states={})
    for b in (*check.CONTROLS, *check.MAIN_BELT):
        before['states'][str(b)] = [None if b in check.MAIN_BELT and t not in check.OLD else 'word'
                                    for t in epochs]
    during = deepcopy(before)
    during.update(candidate=True, inventory={check.COMPANION: check.CANDIDATE},
                  wheel='new-wheel', extension='new-extension')
    for b in check.MAIN_BELT:
        during['states'][str(b)] = ['new']*4
    assert check.compare(before, during, before)['restored']
    for key in ('wheel', 'extension'):
        with pytest.raises(ValueError, match='distinct binary'):
            check.compare(before, dict(during, **{key: before[key]}), before)
    with pytest.raises(ValueError, match='rollback'):
        check.compare(before, during, dict(before, flags=9))
    during['states']['15'][0] = 'wrong'
    with pytest.raises(ValueError, match='control'):
        check.compare(before, during, before)
    during['states']['15'][0] = before['states']['15'][0]
    during['states']['17'][0] = None
    with pytest.raises(ValueError, match='stored-state'):
        check.compare(before, during, before)
