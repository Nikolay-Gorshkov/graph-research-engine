"""Проверка графов §4.3 НИР v12 независимо от вычисления нижней границы."""

from itertools import combinations
from math import isqrt

import pytest

from engine.free_model import Spec
from engine.free_three import three_edges
from engine.free_witness import check_graph


def _graph(n, m):
    p = Spec(n, n - 1, 3, 1, 2, m)
    edges = three_edges(p)
    assert edges is not None
    assert len(edges) == 3 * n * (n + m)
    assert all(0 <= i < j < p.size for i, j in edges)
    return edges, check_graph(p, edges)


@pytest.mark.parametrize("q", range(4, 11))
def test_exact_threshold(q):
    a, b = q // 2, (q + 1) // 2
    n = 4 * a * b
    edges, diameter = _graph(n, q)
    assert diameter == 3
    following, diameter = _graph(n, q + 1)
    assert diameter == 2
    assert following[: len(edges)] == edges
    assert len({v for edge in following[len(edges) :] for v in edge}) == 6 * n

    # До последнего паросочетания проверяем каждый общий путь длины ≤2
    # через пересечение замкнутых окрестностей, включая прямые рёбра.
    width = 3 * n
    closed = [1 << x for x in range(2 * width)]
    for x, y in edges:
        closed[x] |= 1 << y
        closed[y] |= 1 << x
    for start in (0, width):
        own = ((1 << width) - 1) << start
        pairs = combinations(range(start, start + width), 2)
        shared = [closed[x] & closed[y] for x, y in pairs]
        assert all(shared)
        assert sum(not (mask & own) for mask in shared) == 3 * (n // 2) ** 2

    distant = sum(not (x & y) for x in closed[:width] for y in closed[width:])
    assert distant == 6 * (n // 2) * (n // 2 - 2 * b)
    if n == 36:
        assert (len(edges), len(following), distant) == (4536, 4644, 1296)


def test_all_quotas_including_small_exceptions():
    for n in range(4, 21, 2):
        q = isqrt(n - 1) + 1
        for m in range(1, 3 * n + 1):
            _, diameter = _graph(n, m)
            if m < q:
                assert diameter == 3
            elif m > q or n <= 12:
                assert diameter == 2
            else:
                # Строгое утверждение для свидетеля, не запрет иного графа.
                assert diameter <= 3


def test_reject_other_specs():
    for p in (
        Spec(6, 5),
        Spec(6, 5, 3, 1),
        Spec(6, 5, 2, 1, 2, 1),
        Spec(6, 4, 3, 1, 2, 1),
        Spec(6, 5, 3, 2, 2, 1),
        Spec(6, 5, 3, 1, 3, 1),
    ):
        assert three_edges(p) is None
