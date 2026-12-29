"""Двойные накрытия, самодополнительность и минимальность степени при L=2."""

from itertools import combinations

import pytest

from engine import prism_cover, prism_shifts, prism_sums, verify


@pytest.mark.parametrize("k", [7, 9, 11, 13, 15, 17, 19, 21, 23, 25, 27, 29, 39, 65, 101])
def test_signs(k):
    """Проверяет биты обоих типов путей по всему F без разбора случаев."""
    m = 2 * k - 1
    signs, phi, cycle = prism_cover._signed(m)
    assert sorted(phi) == sorted(cycle) == list(range(m))
    adj = [{} for _ in range(m)]
    for (u, v), bit in signs.items():
        assert 0 <= u < v < m and bit in (0, 1)
        adj[u][v] = adj[v][u] = bit
    assert all(len(row) == k - 1 for row in adj)
    for u, v in combinations(range(m), 2):
        assert (v in adj[u]) != (phi[v] in adj[phi[u]])
        if v not in adj[u]:
            common = adj[u].keys() & adj[v].keys()
            assert {adj[u][z] ^ adj[v][z] for z in common} == {0, 1}
    tour = prism_cover._tour(signs, cycle)
    assert sorted(tour) == list(range(2 * m))
    for x, y in zip(tour, tour[1:] + tour[:1], strict=True):
        assert x ^ y == 1 or adj[x // 2][y // 2] == ((x ^ y) & 1)


@pytest.mark.parametrize("k", [5, 7, 9, 11, 13, 15, 17, 21, 25, 31])
def test_diameter(k):
    n = 4 * k - 2
    assert prism_shifts.applies(n, k, 2, 2)
    h, e = prism_shifts.candidate(n, k, 2)
    assert (h, e) == prism_cover.candidate(n, k, 2)
    verify.check(n, k, 1, 0, h, expected=2)
    verify.check(n, k, 2, 2, h, e, expected=2)


@pytest.mark.parametrize("k", [5, 7, 13])
def test_more_edges(k):
    n = 4 * k - 2
    h0, e0 = prism_cover.candidate(n, k, 2)
    for l in (3, n // 2, n - 1, n):
        h, e = prism_cover.candidate(n, k, l)
        assert h == h0 and set(e0) <= set(e)
        verify.rebuild(n, k, 2, l, h, e)


def test_one_less_degree():
    """Проверяет существование оптимального основания для исключения степени K−1."""
    for n, sums, repairs, step in (
        (26, {0, 1, 2, 5, 9, 15}, [(0, 14), (1, 13)], 8),
        (34, {0, 1, 2, 3, 4, 5, 11, 17}, [(0, 18), (1, 17), (2, 19)], 2),
    ):
        order = [x for i in range(n // 2) for x in (step * i % n, (1 - step * i) % n)]
        h, _ = prism_sums.build(n, sums, repairs, order, [])
        verify.check(n, len(sums), 1, 0, h, expected=2)
    for k in range(11, 64, 2):
        n = 4 * k - 2
        r = (k - 5) // 2
        b = 2 * r + 1
        steps = {1, 2, 3, 10, 18} if k == 11 else {*range(1, r + 1), r + b, min(r + 2 * b, 2 * k - 2)}
        closed = {0, *steps, *(-x for x in steps)}
        assert len(closed) == k and len({(x + y) % n for x in closed for y in closed}) == n


@pytest.mark.parametrize("n,k,l", [(10, 3, 2), (22, 6, 2), (25, 7, 2), (26, 7, 1), (26, 7, 27), (-2, 1, 2)])
def test_outside(n, k, l):
    assert not prism_cover.applies(n, k, l)
    assert prism_cover.candidate(n, k, l) is None
