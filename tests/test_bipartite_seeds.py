"""Проверка шестислойных шаблонов без обращения к конструктору графа GRE."""

from collections import deque

import pytest

from engine.bipartite_seeds import construct


@pytest.mark.parametrize("m", range(5, 9))
def test_distances_and_degrees(m):
    n = 2 * m
    edges = construct(m)
    vertices = range(6 * n)
    adj = [set() for _ in vertices]
    for x, y in edges:
        assert 0 <= x < y < 6 * n and x // n != y // n
        assert x not in adj[y]
        adj[x].add(y)
        adj[y].add(x)
    for u in vertices:
        assert len(adj[u]) == 5
        for v in range((u // n) * n, (u // n + 1) * n):
            if (v - u) % 2:
                adj[u].add(v)
        assert len(adj[u]) == m + 5

    for start in vertices:
        distances = [-1] * len(vertices)
        distances[start] = 0
        todo = deque([start])
        while todo:
            u = todo.popleft()
            for v in adj[u]:
                if distances[v] == -1:
                    distances[v] = distances[u] + 1
                    todo.append(v)
        assert min(distances) == 0 and max(distances) == 2


def test_outside_seed():
    assert construct(4) is None
    assert construct(11) is None
