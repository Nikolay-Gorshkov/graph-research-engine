"""Проверки конструкции при L=1 и N=2W−1 без использования критерия троек."""

from collections import Counter
from itertools import combinations

import pytest

from engine import layer_odd
from engine.rules import bound
from engine.verify import check


@pytest.mark.parametrize("q", [3, 5, 7, 9, 15])
def test_bose(q):
    """Каждая пара точек до удаления одной точки встречается ровно один раз."""
    pairs = Counter(pair for t in layer_odd._bose(q) for pair in combinations(sorted(t), 2))
    assert pairs == Counter(combinations(range(3 * q), 2))


def _distances(adj, diameter):
    """Проверяет диаметр умножением булевых матриц с единичной диагональю."""
    rows = [sum(1 << v for v in row) | (1 << u) for u, row in enumerate(adj)]
    all_vertices = (1 << len(adj)) - 1
    for _ in range(1, diameter):
        assert min(rows) < all_vertices
        new = rows.copy()
        for u, neighbors in enumerate(adj):
            for v in neighbors:
                new[u] |= rows[v]
        rows = new
    assert min(rows) == all_vertices


@pytest.mark.parametrize("w", range(4, 45, 2))
def test_odd(w):
    """Обходит все чётные W, доступные при NW ≤ 4096, включая составные модули Бозе."""
    n = 2 * w - 1
    k = n - 3
    h, e = layer_odd.candidate(w)
    base = [{(u - 1) % n, (u + 1) % n} for u in range(n)]
    for i, j in h:
        assert 0 <= i < j < n and j not in base[i]
        base[i].add(j)
        base[j].add(i)
    assert all(len(row) == k for row in base)
    _distances(base, 2)
    adj = [{a * n + v for v in row} for a in range(w) for row in base]
    for i, j in e:
        assert 0 <= i // n < j // n < w and j not in adj[i]
        adj[i].add(j)
        adj[j].add(i)
    assert all(len(row) == k + 1 for row in adj)
    _distances(adj, 3)
    assert bound(n, k, w, 1, cap=2)[0] == 3
    if w <= 12:
        check(n, k, w, 1, h, e, expected=3)


def test_odd_scope(monkeypatch):
    """Отсутствие найденного дизайна оставляет возможность обычного поиска."""
    assert layer_odd.candidate(2) is None
    assert layer_odd.candidate(5) is None
    monkeypatch.setattr(layer_odd.layer_design, "design", lambda lengths: None)
    assert layer_odd.candidate(10) is None
    assert layer_odd.candidate(8) is not None


def _wheel(lengths):
    """Получает колесо с заданными циклами дополнения переворотами участков маршрута."""
    n = sum(lengths)
    missing = [set() for _ in range(n)]
    offset = 0
    for length in lengths:
        for i in range(length):
            u, v = offset + i, offset + (i + 1) % length
            missing[u].add(v)
            missing[v].add(u)
        offset += length
    order = list(range(n))
    while (i := next((i for i in range(n) if order[i] in missing[order[i - 1]]), None)) is not None:
        order = order[i:] + order[:i]
        j = next(
            j
            for j in range(2, n - 1)
            if order[j - 1] not in missing[order[-1]] and order[j] not in missing[order[0]]
        )
        order[:j] = order[:j][::-1]
    return [
        (i, j)
        for i, j in combinations(range(n), 2)
        if 1 < j - i < n - 1 and order[j] not in missing[order[i]]
    ]


@pytest.mark.parametrize(
    "cycles, excluded",
    [
        ((3, 4), True),  # W=4, число обычных пар не позволяет покрытие тройками
        ((7,), False),
        ((3, 4, 4), False),  # W=6, удвоенные тройки вне паросочетания
        ((3, 3, 5), True),
        ((5, 6), False),
        ((3, 5, 7), True),
        ((5, 5, 5), False),
        ((5, 7, 7), True),  # W=10, три нечётных цикла без треугольника
        ((3, 4, 4, 4, 4), True),
        ((5, 5, 5, 5, 7), True),
    ],
)
def test_odd_cycles(cycles, excluded):
    """Отличает доказанный запрет от отсутствия вывода при одном или трёх нечётных циклах."""
    n = sum(cycles)
    w, k = (n + 1) // 2, n - 3
    h = _wheel(cycles)
    args = n, k, w, 1
    edges = layer_odd.fallback(n, w, h)
    d = check(*args, h, edges)["diameter"]
    assert d in (3, 4)
    if excluded:
        assert d == 4
    lower, cert = bound(*args, h=h)
    assert lower == 3 + excluded
    assert any(step["id"] == "odd_cycles" for step in cert) == excluded
    assert bound(*args, h=h, disabled=("odd_cycles",))[0] == 3
    assert bound(*args, cap=2)[0] == 3
