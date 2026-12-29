"""Проверки граничного семейства при трёх слоях нечётного порядка."""

from itertools import combinations

import pytest

from engine import _native, codec, three_odd, verify


@pytest.mark.parametrize("m", [*range(2, 34, 2), 42, 64, 126])
def test_odd_degree_boundary(m):
    """Проверяет инволюцию, покрытие межслойных пар и оба диаметра."""
    n = 2 * m + 1
    h, e = three_odd.candidate(n, m)
    assert h == codec.pairs(set(h)) and len(h) == n * (m - 2) // 2
    assert len(e) == len(set(e)) == 3 * n
    perm = {x: y - n for x, y in e if x < n <= y < 2 * n}
    assert sorted(perm.values()) == list(range(n))
    assert sum(i == perm[i] for i in perm) == 1
    assert all(perm[perm[i]] == i for i in perm)
    assert set(e) == {(a * n + i, b * n + perm[i]) for a, b in combinations(range(3), 2) for i in perm}
    # У покрывающих множеств достаточно проверить объединение. Пересечения допустимы.
    adj = [{(i - 1) % n, (i + 1) % n} for i in range(n)]
    for i, j in h:
        assert 0 <= i < j < n and j not in adj[i]
        adj[i].add(j)
        adj[j].add(i)
    for i in range(n):
        assert len(adj[i]) == m
        assert {i, perm[i], *(perm[u] for u in adj[i])} | adj[perm[i]] == set(range(n))
    assert _native.diameter(n, codec.all_edges(n, 1, h), "bfs") == 2
    assert _native.diameter(3 * n, codec.all_edges(n, 3, h, e), "bfs") == 2
    if m >= 3:  # Проверяющий модуль GRE принимает только степени от трёх.
        verify.check(n, m, 1, 0, h, expected=2)
        verify.check(n, m, 3, 2, h, e, expected=2)


@pytest.mark.parametrize("n,k", [(1, 0), (3, 1), (7, 3), (8, 4), (9, 3), (9, 6), (11, 6)])
def test_odd_scope(n, k):
    """Отклоняет другие порядки и степени, включая ближайшее более плотное семейство."""
    assert three_odd.candidate(n, k) is None
