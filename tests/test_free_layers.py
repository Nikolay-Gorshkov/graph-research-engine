"""Проверка детерминированных стыков через независимый обход по ширине."""

from collections import deque

import pytest

from engine.free_layers import layer_edges
from engine.free_model import Spec
from engine.free_witness import check_graph


@pytest.mark.parametrize(
    "p,diameter",
    [
        (Spec(4, 3, 5, 3), 2),
        (Spec(4, 3, 8, 6), 2),
        (Spec(8, 3, 6, 9), 2),
        (Spec(12, 3, 7, 16), 2),
        (Spec(7, 4, 5, 2), 3),
        (Spec(14, 6, 3, 1), 3),
        (Spec(26, 4, 2, 3), 3),
        (Spec(27, 4, 3, 4), 3),
        (Spec(36, 4, 2, 3), 3),
        (Spec(18, 4, 4, 1), 4),
        (Spec(6, 3, 9, 1), 5),
    ],
)
def test_constructed_diameter(p, diameter):
    edges = layer_edges(p)
    assert edges is not None
    assert edges == layer_edges(p)
    assert check_graph(p, edges) == diameter
    rows = [set() for _ in range(p.size)]
    for x, y in edges:
        assert 0 <= x < y < p.size
        rows[x].add(y)
        rows[y].add(x)
    longest = 0
    for start in range(p.size):
        todo = deque([start])
        dist = {start: 0}
        while todo:
            x = todo.popleft()
            for y in rows[x]:
                if y not in dist:
                    dist[y] = dist[x] + 1
                    todo.append(y)
        assert len(dist) == p.size
        longest = max(longest, max(dist.values()))
    assert longest == diameter


def test_small_remainders():
    for n in range(4, 12):
        for w in range(2, 10):
            for l in range(1, 2 * (w - 1) + 1):
                if n * w * l % 2:
                    continue
                p = Spec(n, n - 1, w, l)
                edges = layer_edges(p)
                if edges is not None:
                    check_graph(p, edges)
                else:
                    # При L≤W−1 метки внутри каждого списка различны.
                    assert l > w - 1


def test_refuse_inapplicable_and_duplicates():
    assert layer_edges(Spec(8, 3)) is None
    assert layer_edges(Spec(8, 3, 2, 1, 2, 1)) is None
    # Транспонирование даёт одно и то же ребро дважды.
    assert layer_edges(Spec(15, 4, 4, 10)) is None
