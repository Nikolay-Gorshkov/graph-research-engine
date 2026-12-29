"""Проверки двухрядных колёс независимым обходом из всех вершин."""

from collections import deque

import pytest

from engine.free_wheel_long import chords, upper


def _bfs(n, k, edges):
    assert len(edges) == n * (k - 2) // 2
    adj = [{(x - 1) % n, (x + 1) % n} for x in range(n)]
    for x, y in edges:
        assert 0 <= x < y < n
        assert y not in adj[x]
        adj[x].add(y)
        adj[y].add(x)
    assert all(len(row) == k for row in adj)
    diameter = 0
    for start in range(n):
        distances = [-1] * n
        distances[start] = 0
        queue = deque([start])
        while queue:
            u = queue.popleft()
            for v in adj[u]:
                if distances[v] < 0:
                    distances[v] = distances[u] + 1
                    queue.append(v)
        assert min(distances) == 0
        diameter = max(diameter, max(distances))
    return diameter


@pytest.mark.parametrize("k", range(3, 11))
def test_lifts(k):
    # Обе стороны смены масштаба, малые модули, чётные и нечётные порядки.
    orders = set(range(k + 1, 49)) | {75, 96, 123, 144, 191, 212, 255, 256}
    for d in (3, 4):
        moore = 1 + k * sum((k - 1) ** j for j in range(d))
        if moore < 256:
            orders.update(range(moore - 2, moore + 3))
    for n in sorted(orders):
        graph = chords(n, k)
        d = upper(n, k)
        if d is None:
            assert not graph
        else:
            assert d == _bfs(n, k, graph), (n, k)


@pytest.mark.parametrize(
    "n,k",
    [
        (22, 4),
        (25, 4),
        (27, 4),
        (28, 4),
        (74, 4),
        (76, 4),
        (34, 5),
        (60, 5),
        (144, 5),
        (152, 5),
        (154, 5),
        (78, 6),
        (88, 6),
        (90, 6),
        (92, 6),
        (244, 6),
        (246, 6),
        (74, 7),
        (109, 8),
        (174, 8),
        (212, 9),
        (197, 10),
        (199, 10),
        (256, 10),
        (188, 6),
        (193, 6),
    ],
)
def test_moore_minimum(n, k):
    d = upper(n, k)
    assert d == _bfs(n, k, chords(n, k))
    assert 1 + k * sum((k - 1) ** i for i in range(d - 1)) < n


@pytest.mark.parametrize("n,k", [(52, 4), (186, 6)])
def test_near_moore(n, k):
    assert upper(n, k) == _bfs(n, k, chords(n, k)) == 4


@pytest.mark.parametrize("n,k", [(512, 3), (512, 9), (164, 8), (92, 6), (276, 5)])
def test_folded_offsets(n, k):
    # Длинные пути и сдвиги, пересекающие границу ряда несколько раз.
    assert upper(n, k) == _bfs(n, k, chords(n, k))


def test_invalid_or_degenerate():
    # При N=80 горизонтальный шаг 2 и 38 в одном ряду совпадают до знака.
    for n, k in [(3, 3), (4, 3), (80, 10), (99, 5), (120, 11), (513, 4), (10**100, 8)]:
        assert upper(n, k) is None
        assert chords(n, k) == []
