"""Контроль масок, расстояний и перехода к поиску по фронту."""

from collections import Counter
from itertools import combinations
from math import comb

import pytest

from engine import verify


def _bfs(adj):
    """Обычный обход из каждой вершины, без битовых операций."""
    hist = Counter()
    diameter, radius = 0, len(adj)
    pair = None
    for source in range(len(adj)):
        dist = {source: 0}
        queue = [source]
        for u in queue:
            for v in adj[u]:
                if v not in dist:
                    dist[v] = dist[u] + 1
                    queue.append(v)
        assert len(dist) == len(adj)
        hist.update(d for v, d in dist.items() if v > source)
        farthest = max(dist.values())
        radius = min(radius, farthest)
        if farthest > diameter:
            diameter = farthest
            pair = [source, max(v for v, d in dist.items() if d == farthest)]
    return dict(
        diameter=diameter,
        radius=radius,
        pair=pair,
        diametral=hist[diameter],
        distances=dict(hist),
        average=sum(d * count for d, count in hist.items()) / comb(len(adj), 2),
    )


@pytest.mark.parametrize(
    ("n", "k", "factor", "diameter", "radius"),
    [(54, 4, 30, 6, 5), (64, 4, 6, 7, 6), (64, 3, 2, 8, 7)],
)
def test_frontier(n, k, factor, diameter, radius):
    """При переходе после шестого шара могут завершиться все, часть или ни один обход."""
    chords = [(i, (i + 2) % n) for i in range(n)] if k == 4 else [(i, i + n // 2) for i in range(n // 2)]
    external = [(n + (i + factor * i * i) % n, i) for i in range(n)]
    adj = verify.rebuild(n, k, 2, 1, chords, external)
    rows, links, lengths = verify._compact(n, k, 2, 1, chords, external)
    assert rows == [sum(1 << v for v in row) for row in adj]
    assert list(map(set, links)) == adj
    assert lengths == ({2: n} if k == 4 else {n // 2: n // 2})
    reference = _bfs(adj)
    assert (reference["diameter"], reference["radius"]) == (diameter, radius)
    assert verify._balls(rows, links) == verify.metrics(adj) == reference
    reference["chord_lengths"] = lengths
    assert verify.check(n, k, 2, 1, reversed(chords), iter(external), expected=diameter) == reference
    with pytest.raises(ValueError):
        verify.check(n, k, 2, 1, chords, external, expected=diameter - 1)


@pytest.mark.parametrize("dense", [False, True])
def test_first_compact_order(dense):
    n = 97
    k = n - 1 if dense else 4
    chords = [(a, b) for a, b in combinations(range(n), 2) if 1 < min(b - a, n + a - b) <= k // 2]
    reference = _bfs(verify.rebuild(n, k, 1, 0, chords))
    reference["chord_lengths"] = {length: n for length in range(2, k // 2 + 1)}
    assert verify.check(n, k, 1, 0, iter(chords)) == reference


def test_repeated_layers():
    n = 25
    h = [(i, (i + s) % n) for s in (2, 5) for i in range(n)]
    e = [(a * n + i, b * n + i) for a, b in combinations(range(4), 2) for i in range(n)]
    adj = verify.rebuild(n, 6, 4, 3, h, e)
    full = [(u, v) for u, row in enumerate(adj) for v in row if u < v]
    reference = _bfs(adj)
    reference["chord_lengths"] = {2: n, 5: n}
    assert verify.check(n, 6, 4, 3, h, e) == verify.check(n, 6, 4, 3, h, e, full=full) == reference
    with pytest.raises(ValueError):
        verify.check(n, 6, 4, 3, h, e, full=full[:-1])


def test_disconnected_layers():
    """В двух одинаковых компонентах фронты не исчерпываются до шестого шага."""
    n = 32
    chords = [(i, (i + 2) % n) for i in range(n)]
    external = [(i + offset, i + n + offset) for offset in (0, 2 * n) for i in range(n)]
    with pytest.raises(ValueError, match="Несвязный"):
        verify.check(n, 4, 4, 1, chords, external)


def test_invalid_compact_input():
    for n, w in (("100", 1), (100, None)):
        with pytest.raises(ValueError):
            verify.check(n, 3, w, 0, ())
    h = [(i, i + 25) for i in range(25)]
    e = [(i, i + 50) for i in range(50)]
    for edge in [(0, 49), (0, 0), (False, 25), (-1, 25), (0, 50), (26, 1), (2, 25)]:
        with pytest.raises(ValueError):
            verify.check(50, 3, 2, 1, [edge, *h[1:]], e)
    for edge in [(0, 25), (0, 0), (False, 50), (-1, 50), (0, 100), (51, 1), (2, 50)]:
        with pytest.raises(ValueError):
            verify.check(50, 3, 2, 1, h, [edge, *e[1:]])
