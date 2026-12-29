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


def test_residual_bases():
    """Сверяет сокращение с прямым перебором определителей без тождества ab=C."""
    for j, w, c, extra in [(102, 10, 1, 1), (700, 25, 5, 2), (167333, 409, 9, 4)]:
        bases = set(check_gap._residual_bases(j, w, c, extra))
        assert bases == set(check_gap._enumerate(j * (3 * j + 2 * w) + c, 2 * j + w + extra, True))
    assert {b - 335075 for _, _, _, b in bases} == {-4, 0, 4}


@pytest.mark.parametrize("extra,c,w", [(49, 1440000, 1439951), (305, 2163366144, 2163365839)])
def test_negative_period_offset(extra, c, w):
    """При x=−1 первый квадрат встречается ровно на границе |ν|=2R+1."""
    with pytest.raises(ValueError, match="квадрат при x=-1"):
        list(check_gap._residual_bases(w * w, w, c, extra))


def _record(j, w, c, z):
    """Независимый пример для r=4, C=9, T=3 и 5 с факторами 3·3 и 1·9."""
    m = j * (3 * j + 2 * w) + c
    d = 2 * j + w + z
    return dict(
        n=2 * m,
        j=j,
        w=w,
        htg=d,
        haar=d,
        cr=d + 4,
        gap=4,
        residual=c,
        center=z,
        step=25139994605,
        shifts=(0, 84137374665, 84137375068),
    )


def test_residual_record():
    data = _record(167333, 409, 9, 0)
    assert check_gap.check_record(4, data) == 38
    for key in ("center", "residual"):
        with pytest.raises(ValueError):
            check_gap.check_record(4, {k: v for k, v in data.items() if k != key})
    for change in (
        {"center": False},
        {"center": 2},
        {"residual": 9.0},
        {"residual": 0},
        {"residual": 8},
        {"shifts": (0, 1, 2)},
        {"step": 3},
    ):
        with pytest.raises(ValueError):
            check_gap.check_record(4, data | change)
    # Размеры и заявленные диаметры пересчитаны согласованно. Ложны нижние оценки.
    with pytest.raises(ValueError, match="меньший диаметр CR"):
        check_gap.check_record(4, _record(167334, 409, 9, 0))
    with pytest.raises(ValueError, match="меньший диаметр HTG"):
        check_gap.check_record(4, _record(3000000, 1633, 100, 1))
    with pytest.raises(ValueError, match="квадрат"):
        check_gap.check_record(4, _record(500000, 600, 9, 1))


def test_uniform_residual_record():
    """При q=11, s=3 центр равен 5, обе ориентации нужны на двух порогах."""
    j, w, c = 36016558083, 179644, 264
    d = 2 * j + w
    data = dict(
        n=2 * (j * (3 * j + 2 * w) + c),
        j=j,
        w=w,
        residual=c,
        center=5,
        htg=d + 5,
        haar=d + 5,
        cr=d + 19,
        gap=14,
        shifts=(0, 1877120031246028096286, 2334954185181241762086),
        step=311370542806001136985,
    )
    assert check_gap.check_record(14, data) == data["n"].bit_length()
    assert {b - d for _, _, _, b in check_gap._residual_bases(j, w, c, 19)} == {-19, -5, 5, 19}
    for z in (4, 6):
        wrong = dict(data, center=z, htg=d + z, haar=d + z, cr=d + z + 14)
        with pytest.raises(ValueError):
            check_gap.check_record(14, wrong)


@pytest.mark.parametrize("r", [3, 14, 25, 45, 99, 200])
def test_uniform_api(r):
    data = ring_gap.exact_separation(r, uniform=True)
    if r in (3, 45):
        assert data == ring_gap.exact_separation(r)
    else:
        z = data["center"]
        assert 1 < z < r
        j, w = data["j"], data["w"]
        bases = check_gap._residual_bases(j, w, data["residual"], r + z)
        assert {b - 2 * j - w for _, _, _, b in bases} == {-r - z, -z, z, r + z}
    assert check_gap.check_record(r, data) == data["n"].bit_length()


@pytest.mark.parametrize("r", [1, 2, 3, 4, 5, 8, 10, 58, 201])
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


@pytest.mark.parametrize("r", [1, 10])
def test_record_cli(r):
    """Принимает оба формата чисел, в том числе изолированно без пакетов GRE."""
    data = ring_gap.exact_separation(r)
    assert check_gap._read(StringIO(json.dumps(data)))["j"] == data["j"]
    encoded = {k: [hex(x) for x in v] if k == "shifts" else hex(v) for k, v in data.items()}
    out = subprocess.check_output(
        [sys.executable, "-I", "-B", check_gap.__file__, "--record", "-"],
        input=json.dumps(encoded),
        text=True,
    )
    assert json.loads(out) == {"gap": r, "bits": data["n"].bit_length()}
