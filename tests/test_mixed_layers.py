"""Независимая проверка рёбер и двухшаговых окрестностей смешанных слоёв."""

import pytest

from engine.mixed_layers import construct


def _check(m, w):
    n = 2 * m
    order = n * w
    edges = construct(m, w)
    assert len(edges) == m * w * (w - 1)
    adj = [set() for _ in range(order)]
    for x, y in edges:
        assert 0 <= x < y < order and x // n != y // n
        adj[x].add(y)
        adj[y].add(x)
    # Проверяем каждую квоту по множествам, так что повтор ребра тоже выявится.
    for x, neighbors in enumerate(adj):
        assert len(neighbors) == w - 1
        base = x // n * n
        neighbors.update(range(base + 1 - x % 2, base + n, 2))
        assert len(neighbors) == m + w - 1 < order - 1
    balls = [sum(1 << y for y in row) for row in adj]
    all_vertices = (1 << order) - 1
    for x, row in enumerate(adj):
        reached = balls[x]
        for y in row:
            reached |= balls[y]
        assert reached == all_vertices


@pytest.mark.parametrize("w", [7, 10, 11, 14, 15])
def test_full_range(w):
    for m in range(1, 2 * (w - 1) + 1):
        _check(m, w)
    assert construct(2 * (w - 1) + 1, w) is None


@pytest.mark.parametrize("w", [18, 19, 26, 27])
def test_boundary(w):
    _check(2 * (w - 1), w)


@pytest.mark.parametrize(("m", "w"), [(3, 3), (10, 6), (0, 7), (3, 8), (3, 9), (24, 13)])
def test_outside_domain(m, w):
    assert construct(m, w) is None
