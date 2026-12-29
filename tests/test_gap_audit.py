"""Проверки независимого воспроизведения §5.1 без длинной серии --full."""

import json
import subprocess
import sys
from io import StringIO

import pytest

from research import check_gap, ring_gap


def test_small_hnf():
    """Перебирает подрешётки без сведения базиса и сверяет три минимума."""
    for m in range(3, 37):
        count, result = check_gap.small_minima(m)
        # Среди sum_{h|m} h форм исключаются h=1 и две при h=m.
        assert count == sum(h for h in range(1, m + 1) if m % h == 0) - 3
        assert result == (
            ring_gap.htg_minima(2 * m)[0],
            ring_gap.haar_minima(2 * m)[0],
            ring_gap.all_minima(2 * m)[0],
        )


def test_columns():
    """Сравнивает все целые столбцы с ускоренной проверкой только точек излома."""
    for p in range(2, 13):
        for q in range(p // 2 + 1):
            for a in range(p):
                for d in range(p, 2 * p + 3):
                    assert check_gap._columns(p, q, a, d) == check_gap._columns(p, q, a, d, True)


def test_determinants():
    """Проверяет отсечки и два критических порога примера с разрывом четыре."""
    for j, w, r in ((4, 2, 0), (10, 3, 0), (50, 5, 1), (64, 5, 2)):
        assert check_gap.classify(j, w, r) == check_gap.classify(j, w, r, narrow=True)
    assert check_gap.classify(125202, 342, 4, narrow=True) == (13, 3, 0)
    assert check_gap.classify(125202, 342, 5, narrow=True) == (16, 6, 3)


@pytest.mark.parametrize("r", [1, 2, 5, 8])
def test_record_independent(monkeypatch, r):
    """После получения записи изолирует проверку от формул и поиска движка."""
    data = ring_gap.exact_separation(r)

    def forbidden(*args, **kwargs):
        raise AssertionError("Проверка вызвала исследуемый алгоритм")

    for name in ("_covers", "_bases", "_steps", "diameter", "haar_diameter", "separation_certificate"):
        monkeypatch.setattr(ring_gap, name, forbidden)
    assert check_gap.check_record(r, data) == data["n"].bit_length()
    moved = [(x + 1) % (data["n"] // 2) for x in reversed(data["shifts"])]
    assert check_gap.check_record(r, dict(data, shifts=moved)) == data["n"].bit_length()


def test_reject_modified():
    """Отклоняет подмену свидетеля, чисел, формата и заявленного разрыва."""
    data = ring_gap.exact_separation(3)
    for change in (
        {"n": data["n"] + 2},
        {"step": 3},
        {"step": True},
        {"shifts": [0, 1, 2]},
        {"shifts": [0, 0, 1]},
        {"shifts": None},
        {"haar": data["htg"]},
        {"cr": data["cr"] + 1},
        {"gap": 1},
        {"j": data["j"] + 1},
    ):
        with pytest.raises(ValueError):
            check_gap.check_record(3, data | change)
    with pytest.raises(ValueError):
        check_gap.check_record(2, data)


@pytest.mark.parametrize("j,w,reason", [(2304, 48, "ось"), (84728, 288, "квадрат")])
def test_lower_obstructions(j, w, reason):
    """Обе ложные заявки согласованы по размерам, но нарушают нижнюю оценку."""
    d = 2 * j + w
    data = dict(n=2 * j * (3 * j + 2 * w), j=j, w=w, htg=d, haar=d + 1, cr=d + 2, gap=1, step=3)
    with pytest.raises(ValueError, match=reason):
        check_gap.check_record(1, data)


def test_record_cli():
    """Принимает оба формата чисел, в том числе изолированно без пакетов GRE."""
    data = ring_gap.exact_separation(1)
    assert check_gap._read(StringIO(json.dumps(data)))["j"] == data["j"]
    encoded = {k: [hex(x) for x in v] if k == "shifts" else hex(v) for k, v in data.items()}
    out = subprocess.check_output(
        [sys.executable, "-I", "-B", check_gap.__file__, "--record", "-"],
        input=json.dumps(encoded),
        text=True,
    )
    assert json.loads(out) == {"gap": 1, "bits": data["n"].bit_length()}
