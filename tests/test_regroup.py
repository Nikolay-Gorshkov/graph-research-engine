"""Независимые обходы оснований и цилиндров после объединения слоёв."""

from collections import Counter

import networkx as nx
import pytest

from engine import regroup, solver
from engine.codec import all_edges, ring


@pytest.mark.parametrize("m", range(3, 19))
def test_paths(m):
    """Проверяет гамильтоновы пути и оба возможных выхода из особой четвёрки."""
    special = m % 4 in (1, 2)
    edges, path = regroup._colored(m) if special else regroup._ordinary(m)
    small = nx.Graph(edges)
    assert sorted(path) == list(range(2 * m + 2))
    assert path[0] == 0 and path[-1] == (2 if special else 1)
    assert nx.is_path(small, path)
    if special:
        assert nx.is_path(small, [x ^ int(x in (2, 3)) for x in path])
    assert nx.diameter(small) == 2
    assert set(dict(small.degree).values()) == {m}


@pytest.mark.parametrize(
    "m,t",
    [
        (3, 3),
        (4, 3),
        (7, 4),
        (8, 3),
        (5, 4),
        (5, 5),
        (6, 4),
        (6, 5),
        (9, 6),
        (10, 5),
        (13, 4),
        (14, 5),
    ],
)
def test_regroup(m, t):
    """Проверяет все пары, включая слои с доминирующими малыми колёсами."""
    n = 2 * t * (m + 1)
    k = m + t - 1
    h, pos = regroup._wheel(m, t)
    assert sorted(pos) == list(range(n))
    assert len(h) == n * (k - 2) // 2
    wheel = nx.Graph(ring(n) + h)
    assert set(dict(wheel.degree).values()) == {k}
    assert nx.diameter(wheel) == 2
    for w in (2, 3):
        l = t * (w - 1)
        assert regroup.applies(n, k, w, l)
        h, e = regroup.candidate(n, k, w, l)
        assert nx.diameter(nx.Graph(all_edges(n, w, h, e))) == 2
        assert solver.verified(n, k, w, l, h, e, 2)[2] == 2


@pytest.mark.parametrize("n,k,t", [(24, 5, 3), (48, 8, 4), (56, 9, 4), (70, 10, 5)])
def test_extension(n, k, t):
    """Проверяет чётность, смену направления цикла и h≡2 по модулю 4."""
    for w in (2, 3, 4, 5):
        minimum = t * (w - 1)
        full = n * (w - 1)
        for l in [*range(minimum, minimum + 2 * w), full - 2, full]:
            h, e = regroup.candidate(n, k, w, l)
            assert all(i // n != j // n for i, j in e)
            assert Counter(i for pair in e for i in pair) == dict.fromkeys(range(n * w), l)
            assert len({tuple(sorted(pair)) for pair in e}) == len(e)
            if l == minimum + 1:
                assert solver.verified(n, k, w, l, h, e, 2)[2] == 2


def test_outside():
    """Проверяет исключённую тройку, ёмкости и ограничения канонизации."""
    for params in (
        (36, 7, 2, 3),
        (24, 5, 2, 2),
        (24, 5, 2, 25),
        (24, 5, 2, 23),
        (25, 5, 2, 3),
        (24, 6, 2, 3),
        (24, 5, 20, 455),
        (24, 5, 171, 510),
    ):
        assert not regroup.applies(*params)
        assert regroup.candidate(*params) is None


def test_parameters():
    """Сравнивает корни квадратного уравнения с прямым перебором делителей."""
    for n in range(12, 161, 2):
        for k in range(3, n // 2 - 1):
            for l in (3, 5, 11, 20):
                expected = next(
                    (
                        (m, t)
                        for t in range(3, l + 1)
                        if (m := k + 1 - t) >= 3 and 2 * t * (m + 1) == n and (t >= 4 or m % 4 in (0, 3))
                    ),
                    None,
                )
                assert regroup._parameters(n, k, 2, l) == expected
