"""Проверка внешних степеней, классов переходов и фактического диаметра."""

from itertools import combinations

import networkx as nx
import pytest

from engine import sparse_layers, verify
from engine.codec import all_edges


@pytest.mark.parametrize(
    ("n", "w", "l", "diameter"),
    [
        (4, 9, 2, 3),  # Ровно по ребру на пару слоёв.
        (5, 6, 2, 3),
        (4, 7, 3, 3),
        (5, 6, 4, 2),
        (4, 5, 3, 2),
        (6, 9, 7, 2),  # Блок 3, исключение 3d=W.
        (4, 13, 9, 2),  # Два блока по три длины.
        (4, 17, 14, 2),
        (6, 4, 2, 2),
        (8, 5, 3, 2),
        (19, 6, 4, 2),
        (24, 7, 5, 2),
        (9, 7, 4, 2),
        (9, 8, 5, 2),
        (17, 9, 6, 2),
    ],
)
def test_complete(n, w, l, diameter):
    h, e = sparse_layers.candidate(n, n - 1, w, l)
    assert sparse_layers.construct(n, n - 1, w, l, h) == e
    verify.check(n, n - 1, w, l, h, e, expected=diameter)
    assert nx.diameter(nx.Graph(all_edges(n, w, h, e))) == diameter
    assert {(x // n, y // n) for x, y in e} == set(combinations(range(w), 2))


@pytest.mark.parametrize(
    ("n", "k", "w", "l"),
    [(6, 3, 4, 2), (7, 4, 4, 2), (8, 4, 7, 3), (10, 6, 7, 3), (12, 7, 9, 3), (9, 6, 5, 2), (11, 6, 6, 4)],
)
def test_two_colors(n, k, w, l):
    """Повторяем на сдвинутой разметке основания, включая неравные доли."""
    h, e = sparse_layers.candidate(n, k, w, l)
    assert nx.diameter(nx.Graph(all_edges(n, w, h, e))) == 3
    verify.check(n, k, w, l, h, e, expected=3)
    h = [((x + 1) % n, (y + 1) % n) for x, y in h]
    fixed = sparse_layers.construct(n, k, w, l, h)
    verify.check(n, k, w, l, h, fixed, expected=3)
    if 2 * k == n:
        # У двудольного K_{k,k} цвета определяются чётностью номера.
        colors = {(x // n, y // n, x % 2, y % 2) for x, y in fixed}
        assert len(colors) == 2 * w * (w - 1)


def test_complete_range():
    """Все допустимые чётности при малых W и N, с проверкой каждой пропущенной пары."""
    for w in range(4, 14):
        for l in range(2, w - 1):
            for n in range(4, 10):
                result = sparse_layers.candidate(n, n - 1, w, l)
                if n * w * l % 2 or n * l < w - 1:
                    assert result is None
                    continue
                h, e = result
                adj = verify.rebuild(n, n - 1, w, l, h, e)
                assert len({(x // n, y // n) for x, y in e}) == w * (w - 1) // 2
                if (
                    n * (w - 1 - l) <= w - 1
                    or (l == w - 2 and n <= (w - 1) * (w - 2 - w % 2))
                    or (l == w - 3 and n <= ((w - 1) // 2) * (w - 5 + w % 2))
                ):
                    for x, y in combinations(range(n * w), 2):
                        assert y in adj[x] or adj[x] & adj[y]


def test_outside():
    for params in [(4, 3, 5, 1), (6, 3, 4, 3), (9, 4, 10, 2), (6, 3, 6, 2), (7, 6, 5, 3)]:
        assert sparse_layers.candidate(*params) is None


def test_without_split():
    # Дополнение связно, хотя K≥N/2. Орбитная схема работает без разбиения.
    h = [(i, (i + 2) % 8) for i in range(8)]
    e = sparse_layers.construct(8, 4, 4, 2, h)
    verify.check(8, 4, 4, 2, h, e, expected=3)
    h, e = sparse_layers.candidate(10, 4, 5, 2)
    verify.check(10, 4, 5, 2, h, e, expected=3)
