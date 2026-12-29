"""Независимые проверки кубических стартов и границ."""

import math
from collections import Counter

import pytest

from engine import _native
from engine.rules import bound
from engine.verify import metrics, rebuild
from research import check_cubic, wheel36


def auto(n):
    """Получает нативную конструкцию без локального поиска."""
    result = _native.search(n, 3, 1, 0, [], [], 0, 0, 0, 1)
    assert result["steps"] == 0
    return tuple(result["chords"]), result["diameter"]


@pytest.mark.parametrize("n", (34, 36, 38))
def test_hamiltonian_classes(n):
    report = wheel36.verify(n)
    expected = {34: {2: 59}, 36: {8: 20, 4: 8}, 38: {8: 27}}
    assert report["multiplicities"] == expected[n]
    # Контроль канонизации и кратностей посредством ядра GRE.
    native = Counter()
    for _, chords in wheel36.wheels(wheel36.decode(n)):
        canonical = tuple(_native.canon(n, 1, chords))
        assert canonical == wheel36.canonical(n, chords)
        native[canonical] += 1
    assert Counter(native.values()) == expected[n]
    assert auto(n) == (report["chords"], 4)


def test_diameter_gap():
    data = wheel36.subclasses()
    assert sum(data["counts"].values()) == 615
    assert [s for s, d in data["minima"].items() if d == 5] == [10, 14]
    assert data["rings"] == [10, 7, 6, 6, 6, 6, 6, 9]
    # Стандартная конструкция НИР v10, независимая от перебора.
    chords = [(i, (i + 10) % 36) for i in range(36) if i % 4 < 2]
    assert metrics(rebuild(36, 3, 1, 0, chords))["diameter"] == 5


def test_bad_input(monkeypatch):
    for invalid in ("", "b", "!" + wheel36.GRAPHS[36][1:], "c" + "?" * 105):
        monkeypatch.setitem(wheel36.GRAPHS, 36, invalid)
        with pytest.raises(ValueError):
            wheel36.decode(36)
    for chords in [[], [(1, 2)], [(0, 0)], [(0, 2), (2, 0)]]:
        with pytest.raises(ValueError):
            wheel36.wheel(4, chords)


def test_small_starts():
    for n, chords in wheel36.starts().items():
        result, diameter = auto(n)
        assert result == chords
        assert metrics(rebuild(n, 3, 1, 0, chords))["diameter"] == diameter
        lb, _ = bound(n, 3)
        assert (lb, diameter) == ((5, 6) if n in (66, 68) else (diameter, diameter))


@pytest.mark.parametrize("n", (22, 40, 42, 44, 46))
def test_cubic_order(n):
    d = 4 if n == 22 else 5
    assert bound(n, 3)[0] == d
    assert bound(n, 3, disabled={"cubic_order"})[0] == d - 1
    assert all(step["id"] != "cubic_order" for step in bound(n, 4)[1])


@pytest.mark.parametrize("n", (134, 254, 256, 282, 284, 510, 512, 514, 1024, 4096))
def test_growth(n):
    chords, d = auto(n)
    assert auto(n) == (chords, d)
    assert check_cubic.growth(n, chords) == d
    assert d < check_cubic.previous(n)
    assert d <= 2 * math.ceil(math.log2(n // 2)) + 5
    if n <= 514:
        assert len(wheel36.distances(rebuild(n, 3, 1, 0, chords))) == d
    if n == 4096:
        assert d == 15


@pytest.mark.parametrize("n", (192, 196, 200, 208))
def test_seven(n):
    assert auto(n) == (check_cubic.seven(n), 7)
    assert bound(n, 3)[0] == 7


def test_reject_short_cycles_and_wrong_labels(monkeypatch):
    # Противоположные хорды дают четырёхугольники при N=134.
    with pytest.raises(ArithmeticError, match="рост шара"):
        check_cubic.growth(134, [(i, i + 67) for i in range(67)])
    prefix = check_cubic.PREFIX[196]
    monkeypatch.setitem(check_cubic.PREFIX, 196, (prefix[1], prefix[0], *prefix[2:]))
    with pytest.raises(ArithmeticError, match="смежность"):
        check_cubic.seven(196)


def test_exoo_and_periods():
    periods = {96, 98, 100, 102, 104, 108, 110}
    for n, chords in wheel36.large_starts().items():
        result, d = auto(n)
        assert result == chords
        assert d == metrics(rebuild(n, 3, 1, 0, chords))["diameter"]
        assert d == (6 if n <= 88 or n in periods or n == 132 else 7)
        if n in periods or n == 132:
            assert bound(n, 3)[0] == 6
        else:
            assert bound(n, 3)[0] < d
    assert wheel36.distances(wheel36.wheel(132, wheel36.exoo())) == (198, 396, 789, 1558, 2997, 2708)


def test_period_rejected():
    with pytest.raises(ValueError):
        wheel36.periodic(10, (3, 4, 5))
    with pytest.raises(ArithmeticError):
        wheel36.periodic(10, (2, 3))
