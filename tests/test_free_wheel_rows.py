"""Независимые обходы всех вершин для § 2.5 НИР v13."""

from collections import Counter, deque

import pytest

from engine import free_wheel_rows as rows
from engine.free_model import Spec
from engine.free_wheel import binary_chords


def _cycle(n):
    return [(x, (x + 1) % n) for x in range(n)]


def _profiles(n, k, edges):
    adj = [set() for _ in range(n)]
    for x, y in edges:
        assert 0 <= x < n and 0 <= y < n and x != y and y not in adj[x]
        adj[x].add(y)
        adj[y].add(x)
    assert all(len(row) == k and (x + 1) % n in row for x, row in enumerate(adj))
    out = []
    for start in range(n):
        dist = [-1] * n
        dist[start] = 0
        q = deque([start])
        while q:
            u = q.popleft()
            for v in adj[u]:
                if dist[v] < 0:
                    dist[v] = dist[u] + 1
                    q.append(v)
        assert min(dist) == 0
        counts = Counter(dist)
        out.append(tuple(sum(counts[j] for j in range(i + 1)) for i in range(len(counts))))
    return out


def test_binary_explicit():
    for m in range(3, 18):
        t = m - (1 - m % 2)
        for k in range(3, m + 1):
            for n in range(2 * m, 2 * m + 2):
                if n * k % 2:
                    continue
                for opposite in (False, True):
                    if opposite and (k < 5 or k % 2 == 0):
                        continue
                    chords = binary_chords(n, k, opposite=opposite)
                    if opposite:
                        assert all((i, i + m) in chords for i in range(m))
                    profiles = _profiles(n, k, _cycle(n) + chords)
                    assert max(map(len, profiles)) - 1 <= 2 * (t - 1).bit_length() + 2 + 2 * (n % 2)


@pytest.mark.parametrize("n,k,op", [(11, 3, False), (10, 6, False), (12, 4, True), (12, 3, True)])
def test_binary_domain(n, k, op):
    with pytest.raises(ValueError):
        binary_chords(n, k, opposite=op)


@pytest.mark.parametrize("k", range(4, 11))
def test_shift_certificates(k):
    for n in range(k + 1, 513):
        cert = rows.certificate(n, k)
        if not cert:
            continue
        d, _, _ = cert
        profiles = _profiles(n, k, rows.edges(Spec(n, k)))
        assert max(map(len, profiles)) - 1 == d
        assert n > 1 + k * sum((k - 1) ** i for i in range(d - 1))


def test_wheel_table():
    for n, sizes in [(30, (15, 14, 14)), (36, (17, 17, 17))]:
        profiles = _profiles(n, 4, rows.edges(Spec(n, 4)))
        assert all(p == (1, 5, sizes[i % 3], n) for i, p in enumerate(profiles))
    arcs = rows._cycle(3) + ((0, 2, 2), (1, 0, 11), (2, 1, 5))
    assert not rows._simple(11, 4, 3, arcs)
    assert rows.certificate(33, 4) is None
    assert rows.edges(Spec(30, 4, 2, 1)) is None
    assert rows.certificate(10**60, 6) is None


def test_wheel_figure():
    edges = [
        (0, 5),
        (1, 17),
        (2, 13),
        (3, 9),
        (4, 19),
        (6, 12),
        (7, 18),
        (8, 15),
        (10, 21),
        (11, 16),
        (14, 20),
    ]
    profiles = _profiles(22, 3, _cycle(22) + edges)
    assert Counter(p[3] for p in profiles) == {19: 4, 20: 6, 21: 12}
    assert all(p[4] == 22 for p in profiles)
