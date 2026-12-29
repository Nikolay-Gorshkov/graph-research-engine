"""Независимые обходы носителя и цилиндра для конструкций полных оснований."""

from collections import Counter, deque
from itertools import combinations

import pytest

from engine.layer_geometry import _shifts, support


def _diameter(order, edges):
    adj = [[] for _ in range(order)]
    for i, j in edges:
        adj[i].append(j)
        adj[j].append(i)
    answer = 0
    for start in range(order):
        dist = {start: 0}
        queue = deque([start])
        while queue:
            i = queue.popleft()
            for j in adj[i]:
                if j not in dist:
                    dist[j] = dist[i] + 1
                    queue.append(j)
        assert len(dist) == order
        answer = max(answer, max(dist.values()))
    return answer


def _regular(n, w):
    edges = support(n, w)
    assert edges and len(edges) == len(set(edges)) == n * w // 2
    assert all(0 <= i < j < w for i, j in edges)
    assert Counter(i for pair in edges for i in pair) == {i: n for i in range(w)}
    return edges


@pytest.mark.parametrize(
    "n,w,d",
    [(4, 13, 5), (6, 31, 5), (7, 50, 5), (8, 57, 5), (4, 16, 6), (5, 26, 6), (6, 62, 6), (8, 94, 6)],
)
def test_complete_layers(n, w, d):
    edges = _regular(n, w)
    assert _diameter(w, edges) == d - 3
    layers = [list(range(n * i, n * (i + 1))) for i in range(w)]
    cylinder = [pair for layer in layers for pair in combinations(layer, 2)]
    cylinder.extend((layers[a].pop(), layers[b].pop()) for a, b in edges)
    assert not any(layers)
    assert _diameter(n * w, cylinder) == d


def test_projective_planes():
    for q in (2, 3, 5, 7, 11, 13):
        v = q * q + q + 1
        if q % 2:
            assert _diameter(v, _regular(q + 1, v)) == 2
        assert _diameter(2 * v, _regular(q + 1, 2 * v)) == 3


def test_difference_family():
    # Гарантированная полоса и дополнительные 34 архивных случая, включая два на W=N².
    archived = {
        6: [*range(36, 58, 2), 62],
        7: [*range(52, 76, 2), 78],
        8: list(range(64, 82, 2)),
    }
    assert sum(map(len, archived.values())) == 34
    for n in range(4, 17):
        stop = 4 * ((n + 1) ** 2 // 4) - 2
        for w in set(range(n * n + n % 2, stop + 1, 2)) | set(archived.get(n, [])):
            if (n, w) == (7, 50):
                continue
            edges = _regular(n, w)
            assert all(i < w // 2 <= j for i, j in edges)
            assert _diameter(w, edges) == 3


def test_wichmann():
    # Независимая сверка всех расстояний на линейке и обоих краёв полосы.
    for n in range(4, 101):
        length = max((4 * r + 3) * (n - 3 * r - 2) + r for r in range((n - 3) // 4 + 1))
        marks = _shifts(n, 2 * length + 1)
        assert len(set(marks)) == n
        assert {b - a for a, b in combinations(marks, 2)} == set(range(1, length + 1))
        for m in ((n * n + 1) // 2, 2 * length + 1):
            assert {(b - a) % m for a in marks for b in marks} == set(range(m))
    assert _diameter(230, _regular(13, 230)) == 3


def test_no_certificate():
    for n, w in [(4, 8), (6, 60), (5, 21), (10, 91), (6, 64), (7, 55)]:
        assert support(n, w) is None
