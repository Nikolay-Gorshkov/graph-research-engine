"""Независимые обходы и инварианты конструкций с разными переходами."""

from collections import Counter
from itertools import combinations

import networkx as nx
import pytest

from engine import multilift, solver
from engine.codec import all_edges, ring


@pytest.mark.parametrize("k", [5, 6, 9, 10, 13, 14, 17, 18])
def test_boundary(k):
    """Перебирает все пары вершин оснований и цилиндров обеих чётностей."""
    n = 2 * k + 2
    for w in (3, 4, 5, 6, 7):
        l = max(3, w - 1)
        h, e = multilift.candidate(n, k, w, l)
        wheel = nx.Graph(ring(n) + h)
        assert set(dict(wheel.degree).values()) == {k}
        assert nx.diameter(wheel) == 2
        assert nx.diameter(nx.Graph(all_edges(n, w, h, e))) == 2
        assert solver.verified(n, k, w, l, h, e, 2)[2] == 2


def test_special():
    """Проверяет все направленные переходы в четвёрке и доступность посредников."""
    for w in range(4, 17):
        for a, b in combinations(range(w), 2):
            for x in range(4):
                y = multilift._special(a, b, w, x)
                assert multilift._special(b, a, w, y) == x
                reachable = {y, y ^ 1}
                for c in set(range(w)) - {a, b}:
                    z = multilift._special(a, c, w, x)
                    reachable.add(multilift._special(c, b, w, z))
                assert reachable == set(range(4))


@pytest.mark.parametrize("n,k", [(12, 5), (14, 6)])
def test_extension(n, k):
    """Все остатки степени, включая три слоя и заполнение всех переходов."""
    for w in range(3, 8):
        for l in range(max(3, w - 1), n * (w - 1) + 1):
            h, e = multilift.candidate(n, k, w, l)
            assert all(i // n != j // n for i, j in e)
            assert Counter(i for pair in e for i in pair) == dict.fromkeys(range(n * w), l)
            assert len({tuple(sorted(pair)) for pair in e}) == len(e)
            if w == 3 or l in (w, 2 * w - 1, n * (w - 1)):
                assert nx.diameter(nx.Graph(all_edges(n, w, h, e))) == 2


def test_outside():
    """У подзадачи трёх слоёв без дополнительных рёбер диаметр три."""
    for args in ((12, 5, 3, 2), (12, 5, 4, 2), (12, 5, 4, 37), (8, 3, 4, 3), (10, 4, 4, 3)):
        assert multilift.candidate(*args) is None


@pytest.mark.parametrize(
    "m,q", [(4, 2), (5, 2), (6, 2), (7, 2), (8, 2), (3, 5), (5, 3), (6, 3), (7, 4), (8, 5)]
)
def test_groups(m, q):
    """Независимо проверяет все внутренние степени, включая исправление чётности."""
    n = 2 * m * q
    minimum = q + m - 1 + m * (m - 1) // 2 % 2
    for k in range(minimum, n // 2 - 1):
        h, pos = multilift._grouped_wheel(m, q, k)
        assert sorted(pos) == list(range(n))
        wheel = nx.Graph(ring(n) + h)
        assert len(h) == n * (k - 2) // 2
        assert set(dict(wheel.degree).values()) == {k}
        assert nx.diameter(wheel) == 2
    for w in (2, 3, 4, 5):
        l = q * (w - 1)
        h, e = multilift.grouped(n, minimum, w, l)
        assert nx.diameter(nx.Graph(all_edges(n, w, h, e))) == 2
        assert solver.verified(n, minimum, w, l, h, e, 2)[2] == 2


def test_grouped_extension():
    """Проверяет все остатки, включая чётную и нечётную длину кольца слоёв."""
    n, k = 16, 6
    for w in range(2, 8):
        for l in range(2 * (w - 1), n * (w - 1) + 1):
            h, e = multilift.grouped(n, k, w, l)
            assert all(i // n != j // n for i, j in e)
            assert Counter(i for pair in e for i in pair) == dict.fromkeys(range(n * w), l)
            assert len({tuple(sorted(pair)) for pair in e}) == len(e)
            if l <= 3 * (w - 1):
                assert nx.diameter(nx.Graph(all_edges(n, w, h, e))) == 2


def test_grouped_outside():
    """Неподходящие делители и параметры не дают ложных сертификатов."""
    for args in (
        (16, 6, 1, 0),
        (16, 6, 2, 1),
        (16, 6, 2, 17),
        (16, 7, 2, 2),
        (18, 7, 2, 2),
        (17, 6, 2, 2),
        (16, 4, 2, 2),
    ):
        assert multilift.grouped(*args) is None


@pytest.mark.parametrize(
    "n,k,w,l",
    [
        (16, 5, 2, 2),
        (16, 6, 2, 2),
        (16, 6, 16, 31),
        (16, 6, 32, 63),
        (11, 4, 21, 20),
        (13, 4, 25, 24),
        (16, 5, 31, 31),
        (16, 6, 32, 32),
        (25, 8, 49, 48),
        (27, 8, 53, 52),
        (11, 4, 122, 121),
    ],
)
def test_expanded(n, k, w, l):
    """Проверяет простые поля, расширения, четыре координаты и канонизацию."""
    assert multilift.applies(n, k, w, l)
    h, e = multilift.expanded(n, k, w, l)
    assert solver.verified(n, k, w, l, h, e, 2)[2] == 2
    assert nx.diameter(nx.Graph(ring(n) + h)) == 2
    external = nx.Graph(e)
    assert len(e) == external.number_of_edges() == n * w * l // 2
    assert set(dict(external.degree).values()) == {l}
    if w >= 2 * n - 1 and l < 2 * (w - 1):
        # Между слоями даже без рёбер основания хватает двух шагов.
        for x in range(n * w):
            reached = set(external[x])
            for y in external[x]:
                reached.update(external[y])
            assert len(reached | set(range(x // n * n, (x // n + 1) * n))) == n * w


def test_expanded_outside():
    """Области отсутствия подходящего основания, поля и лимиты канонизации."""
    for args in (
        (11, 4, 20, 19),
        (11, 4, 21, 21),
        (13, 4, 25, 22),
        (15, 6, 29, 28),
        (19, 4, 37, 36),
        (16, 6, 2, 15),
        (16, 6, 32, 495),
        (16, 6, 257, 512),
        (13, 5, 25, 24),
    ):
        assert not multilift.applies(*args)
        assert multilift.expanded(*args) is None
