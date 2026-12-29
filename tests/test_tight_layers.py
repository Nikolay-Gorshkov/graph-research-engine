"""Спектральный запрет и конструкции при W≥4, L=W−1, N=2K+W−1."""

from itertools import combinations

import pytest

from engine import tight_layers, verify


def _check(n, k, w, h, edges):
    """Проверяет диаметры объединением замкнутых окрестностей, без сведения к полям."""
    base = [{i, (i - 1) % n, (i + 1) % n} for i in range(n)]
    for i, j in h:
        assert 0 <= i < j < n and j not in base[i]
        base[i].add(j)
        base[j].add(i)
    assert all(len(row) == k + 1 for row in base)
    adj = [{v + a * n for v in row} for a in range(w) for row in base]
    for i, j in edges:
        assert 0 <= i // n < j // n < w and j not in adj[i]
        adj[i].add(j)
        adj[j].add(i)
    assert all(len(row) == k + w for row in adj)
    for graph in (base, adj):
        masks = [sum(1 << v for v in row) for row in graph]
        for row in graph:
            covered = 0
            for v in row:
                covered |= masks[v]
            assert covered.bit_count() == len(graph)


@pytest.mark.parametrize(
    "w,t", [(9, 1), (13, 1), (17, 1), (25, 1), (5, 5), (7, 3), (9, 5), (11, 3), (27, 3)]
)
def test_biaffine_layers(w, t):
    """Включает непростые поля, раздувания и случай за пределом NW=4096."""
    n = 2 * w * t
    k = (n - w + 1) // 2
    h, e = tight_layers.candidate(n, k, w)
    _check(n, k, w, h, e)
    assert not tight_layers.impossible(n, k, w)
    adj = verify.rebuild(n, k, 1, 0, h)
    assert not tight_layers.fixed_impossible(adj, w)
    if n * w < 500:
        verify.check(n, k, 1, 0, h, expected=2)
        verify.check(n, k, w, w - 1, h, e, expected=2)


@pytest.mark.parametrize("w,t", [(5, 3), (5, 7), (5, 11), (9, 3), (9, 7), (17, 3), (17, 7), (33, 3)])
def test_projective_layers(w, t):
    """Проверяет проективную прямую, включая отдельный цикл для t=3."""
    n = 2 * (w - 2) * t
    k = (n - w + 1) // 2
    h, e = tight_layers.candidate(n, k, w)
    _check(n, k, w, h, e)
    assert not tight_layers.impossible(n, k, w)
    adj = verify.rebuild(n, k, 1, 0, h)
    assert not tight_layers.fixed_impossible(adj, w)
    if n * w < 500:
        verify.check(n, k, 1, 0, h, expected=2)
        verify.check(n, k, w, w - 1, h, e, expected=2)


@pytest.mark.parametrize("w", [49, 81, 125])
def test_large_field_paths(w):
    """Проверяет общие концы путей и наличие всех требуемых рёбер в составных полях."""
    p, degree = tight_layers._prime_power(w)
    add, mul = tight_layers._field(w, p, degree)
    neg = [row.index(0) for row in add]
    assert all(len(set(row)) == w for row in mul[1:])
    first, second, keep, omit = tight_layers._paths(w, p, degree, add, neg)
    assert first[:: w - 1] == second[:: w - 1]
    assert keep.isdisjoint(omit)
    for path, required in ((first, keep), (second, omit)):
        assert sorted(path) == list(range(w))
        assert all(add[neg[a]][b] in required for a, b in zip(path, path[1:]))
        reached = {0, *required, *(add[a][b] for a, b in combinations(required, 2))}
        reached.update(add[a][a] for a in required)
        assert len(reached) == w


def test_even_excluded():
    """Включает W=4, для которого имеется также независимое доказательство перестановками."""
    for w in range(4, 66, 2):
        for k in (4, 6, 8, 24, 128):
            n = 2 * k + w - 1
            assert tight_layers.impossible(n, k, w)
            assert tight_layers.candidate(n, k, w) is None


def test_triangle_obstruction():
    """Сверяет след куба для W−1=2^m, когда ненулевая разность кратностей единственна."""
    for w in (5, 9, 17, 33):
        for k in range(w, 60):
            n = 2 * k + w - 1
            triangles = (2 * k + 1) ** 3 + (w - 2) ** 3 - n * (12 * k + 1)
            bad_parity = n < 4 * (w - 2) and n % 4 == 0
            assert tight_layers.impossible(n, k, w) == (bool(triangles % 48) or bad_parity)
    assert tight_layers.impossible(24, 8, 9)
    assert tight_layers.impossible(10, 3, 5)
    assert tight_layers.candidate(10, 3, 5) is None


@pytest.mark.parametrize("n,k,w", [(10, 4, 3), (10, 4, 4), (13, 5, 4), (7, 2, 4), (-1, -3, 5), (0, 0, 1)])
def test_outside(n, k, w):
    """Соседние и недопустимые параметры не дают ни свидетельства, ни запрета."""
    assert not tight_layers.impossible(n, k, w)
    assert tight_layers.candidate(n, k, w) is None


def _traces_direct(adj):
    """Считает взвешенные замкнутые маршруты без упаковки матрицы."""
    n = len(adj)
    totals = [0] * 8
    for start in range(n):
        ways = [int(i == start) for i in range(n)]
        for power in range(1, 8):
            ways = [ways[u] + 2 * sum(ways[v] for v in row) for u, row in enumerate(adj)]
            totals[power] += ways[start]
    return [totals[p] - (2 * len(adj[0]) + 1) ** p for p in (1, 3, 5, 7)]


@pytest.mark.parametrize(
    "n,w,steps,cube",
    [
        (16, 5, [1, 2, 6], -261),
        (26, 5, [1, 2, 3, 4, 8, 13], 27),
        (20, 7, [1, 2, 5, 10], 245),
    ],
)
def test_fixed_moments(n, w, steps, cube):
    """У циркулянтов одинаковые профили. Второй пример проходит даже проверку треугольников."""
    adj = [{(u + s) % n for x in steps for s in (x, -x)} for u in range(n)]
    k = len(adj[0])
    assert n == 2 * k + w - 1
    assert {0, *adj[0], *((a + b) % n for a in adj[0] for b in adj[0])} == set(range(n))
    direct = _traces_direct(adj)
    assert direct[:2] == [w - 2, cube]
    assert list(tight_layers._odd_traces(adj, 3)) == direct[2:]
    if n == 26:
        assert direct[1] == 3**3 and direct[2] == 41843 != 3**5
        assert not tight_layers.impossible(n, k, w)
    assert tight_layers.fixed_impossible(adj, w)
    assert not tight_layers.fixed_impossible(adj, w + 2)


def test_trace_interpolation():
    """Возможные кратности восстанавливаются точно, включая отрицательные."""
    alpha = {3: -7, 9: 2, 11: 4}
    periods = {3: 7, 9: 1, 11: 2}
    traces = [sum(a * d**p for d, a in alpha.items()) for p in (1, 3, 5, 7)]
    assert not tight_layers._unbalanced(traces, periods, 14)
    assert tight_layers._unbalanced(traces, periods, 13)
    assert tight_layers._unbalanced(traces, {**periods, 11: 3}, 14)
    traces[-1] += 1
    assert tight_layers._unbalanced(traces, periods, 14)


@pytest.mark.parametrize(
    "n,w,steps,value,total,occupied",
    [
        (26, 5, [1, 2, 4, 5, 8, 13], 5, 5, 5),
        (26, 7, [1, 2, 3, 7, 12], 5, 6, 4),
        (34, 9, [1, 2, 3, 4, 8, 12, 17], 7, 2, 2),
        (34, 11, [1, 2, 3, 4, 8, 14], 7, 2, 2),
    ],
)
def test_fixed_pair_capacity(n, w, steps, value, total, occupied):
    """Следы до пятого включительно допускают решение, но H и H' пересеклись бы."""
    adj = [{(u + s) % n for x in steps for s in (x, -x)} for u in range(n)]
    k = len(adj[0])
    assert n == 2 * k + w - 1 and not tight_layers.impossible(n, k, w)
    assert _traces_direct(adj)[:3] == [(w - 2) ** p for p in (1, 3, 5)]
    for i, row in enumerate(adj):
        peers = {j for j in range(n) if j != i and len(row & adj[j]) + (j in row) == value}
        assert len(peers) == total < 2 * occupied
        assert len(peers & row) == occupied
        assert all(j in row or j == i or row & adj[j] for j in range(n))
    assert tight_layers.fixed_impossible(adj, w)
