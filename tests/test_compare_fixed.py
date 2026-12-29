"""Воспроизводимость одного стартового пакета для каждой из ветвей оценки R."""

import pytest

from research import compare_fixed as fixed


@pytest.mark.parametrize(("w", "l", "diameter"), [(4, 3, 2), (6, 5, 3), (6, 6, 2)])
def test_repeatable_start(w, l, diameter, tmp_path):
    a, b = [fixed.trial(12, w, l, tmp_path / name) for name in ("first", "second")]
    assert a == b
    assert a["status"] == "MINIMUM" and a["lb"] == a["ub"] == diameter


def test_paired_scope():
    assert len(set(fixed.PANEL)) == len(fixed.PANEL) == 36
    results = [dict(n=2 * m, k=m, w=w, l=l, seed=10, lb=2, ub=3, status="UPPER") for m, w, l in fixed.PANEL]
    assert fixed.compare(results, results)["smaller_upper"] == 0
    with pytest.raises(ValueError):
        fixed.compare(results, results[1:])
    with pytest.raises(ValueError):
        fixed.compare(results, [dict(r, seed=8) for r in results])
    with pytest.raises(ValueError):
        fixed.compare(results, [dict(r, lb=4, ub=4) for r in results])
