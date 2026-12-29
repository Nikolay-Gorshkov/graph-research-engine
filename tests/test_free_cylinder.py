"""Независимые проверки конструкций главы 3 и запретов при свободном H."""

from collections import Counter, deque
from itertools import combinations, permutations, product
from math import isqrt

import pytest

from engine.free_cylinder import _SIX_FOURS, _cyclic_packing, _ring, _sum_pairs, cylinder_bounds
from engine.free_model import Spec


def _interval(*args):
    bounds = cylinder_bounds(Spec(*args))
    assert all(b.reason for b in bounds)
    lo = max(b.lo for b in bounds if b.lo is not None)
    hi = min(b.hi for b in bounds if b.hi is not None)
    assert lo <= hi
    return lo, hi


def _diameter(n, edges):
    """Расстояния обычной очередью, без использования решателя GRE."""
    adj = [set() for _ in range(n)]
    for x, y in edges:
        assert x != y and y not in adj[x]
        adj[x].add(y)
        adj[y].add(x)
    answer = 0
    for start in range(n):
        queue, dist = deque([start]), {start: 0}
        while queue:
            x = queue.popleft()
            for y in adj[x]:
                if y not in dist:
                    dist[y] = dist[x] + 1
                    queue.append(y)
        assert len(dist) == n
        answer = max(answer, max(dist.values()))
    return answer


def test_prism_vs_bipartite():
    # Все допустимые кубические колёса на C6 и все соединения двух копий.
    ring = [(x, (x + 1) % 6) for x in range(6)]
    chords = [(i, j) for i, j in combinations(range(6), 2) if 1 < j - i < 5]
    local = []
    for matching in combinations(chords, 3):
        if len({v for e in matching for v in e}) != 6:
            continue
        wheel = ring + list(matching)
        pair = wheel + [(i + 6, j + 6) for i, j in wheel]
        local.append(min(_diameter(12, pair + list(enumerate(p))) for p in permutations(range(6, 12))))
    assert sorted(local) == [2, 2, 2, 3]
    assert _interval(6, 3, 2, 1) == (min(local),) * 2


def test_groups_and_thresholds():
    for l in range(1, 257):
        assert _interval(128, 33, 3, l) == ((3, 3) if l < 4 else (2, 2))
    assert _interval(80, 21, 3, 1) == (3, 3)  # s = 6a-4
    assert _interval(76, 20, 3, 1)[1] > 3  # Для s = 6a-5 теорема неприменима.
    # s не целое, но два отражения на пару слоёв дают диаметр два.
    assert _interval(126, 33, 3, 4) == (2, 2)
    assert _interval(6, 5, 3, 12) == (1, 1)
    assert _interval(6, 3, 3, 12) == (2, 2)


@pytest.mark.parametrize(
    "n,k,w,l",
    [(10, 3, 5, 19), (17, 4, 4, 16), (20, 3, 3, 13), (21, 4, 5, 26), (30, 3, 2, 8)],
)
def test_difference_transitions(n, k, w, l):
    """Строим граф из доказательства, включая нечётные остатки при W нечётном."""
    m = n // 2
    a = min(k, isqrt(m + 1))
    q, rem = divmod(l, w - 1)
    shifts = set(range(a)) | set(range(a - 1, m, a)) | {m}
    assert len(shifts) <= q and _sum_pairs(n, k, q)
    shifts.update(sorted(set(range(n - 1)) - shifts)[: q - len(shifts)])
    sums = set(range(k)) if n % 2 else set(range(1, k + 1))
    wheel = [(x, y) for x, y in combinations(range(n), 2) if (x + y) % n in sums]
    if n % 2:
        wheel += [(i, i + m + 1) for i in range(k // 2)]
        cycle = [0] + [v for i in range(1, m + 1) for v in (i, n - i)]
    else:
        wheel += [(i, i + m) for i in range(1, k // 2 + 1)]
        cycle = [v for i in range(0, n, 2) for v in (i, (1 - i) % n)]
    assert set(cycle) == set(range(n))
    assert all(tuple(sorted(e)) in wheel for e in zip(cycle, cycle[1:] + cycle[:1]))
    edges = [(u + i * n, v + i * n) for i in range(w) for u, v in wheel]
    for i, j in combinations(range(w), 2):
        steps = shifts.copy()
        delta = min(j - i, w - j + i)
        if delta <= rem // 2 or (rem % 2 and 2 * delta == w):
            steps.add(n - 1)
        if j - i > w // 2:
            i, j = j, i
        edges.extend((n * i + u, n * j + (u + d) % n) for u in range(n) for d in steps)
    if w % 2 and rem % 2:
        for i in range(w):
            j = (i + rem // 2 + 1) % w
            edges.extend((i * n + x, j * n + (x - 1) % n) for x in range(0, n, 2))
    assert set(Counter(i for e in edges for i in e).values()) == {k + l}
    assert _diameter(n * w, edges) == 2
    assert _interval(n, k, w, l) == (2, 2)


@pytest.mark.parametrize("n,k,q", [(39, 10, 3), (58, 12, 4), (13, 4, 2), (126, 33, 2)])
def test_repeated_prism(n, k, q):
    from engine import prism_sums
    from engine.prism_shifts import _sums, _width

    d = _width(n, k, q)
    chords, external = _sums(n, k, q, d) if d else prism_sums.candidate(n, k, q)
    wheel = [(i, (i + 1) % n) for i in range(n)] + list(chords)
    edges = [(u + i * n, v + i * n) for i in range(3) for u, v in wheel]
    for i, j in combinations(range(3), 2):
        edges.extend((n * i + u, n * (j - 1) + v) for u, v in external)
    assert set(Counter(i for e in edges for i in e).values()) == {k + 2 * q}
    assert _diameter(n * 3, edges) == 2
    assert _interval(n, k, 3, 2 * q) == (2, 2)


def test_three_steps_and_even_layers():
    for n, k, q in ((20, 3, 4), (32, 4, 4), (31, 4, 4)):
        sums = range(k) if n % 2 else range(1, k + 1)
        end = (n - k + 1) // 2
        shifts = set(range(k // 2, end, k)) | {end}
        assert len(shifts) <= q
        assert {(b + sign * x) % n for b, x, sign in product(sums, shifts, (-1, 1))} == set(range(n))
        assert _interval(n, k, 2, q)[1] <= 3
    k = 10**30
    assert _interval(2 * k + 7, k, 8, 7)[0] >= 3


def test_six_complete_layers():
    for w in (6, 12):
        edges = [(i + a, i + b) for i in range(0, 4 * w, 4) for a, b in combinations(range(4), 2)]
        for i in range(0, 4 * w, 24):
            edges.extend((i + a, i + b) for a, row in enumerate(_SIX_FOURS) for b in row)
        for i, j in combinations(range(w), 2):
            if i // 6 != j // 6:
                edges.extend((4 * i + a, 4 * j + a) for a in range(4))
        assert set(Counter(i for e in edges for i in e).values()) == {w}
        assert _diameter(4 * w, edges) == 2
        assert _interval(4, 3, w, w - 3) == (2, 2)


def test_half_links():
    for m, k, w, l in [(3, 3, 5, 3), (3, 4, 5, 2), (4, 5, 6, 3), (5, 8, 8, 4)]:
        n = 2 * m
        d = w - 1 - l
        omit = (m * (k - m)) % 2
        wheel = [(x, y + m) for x, y in product(range(m), repeat=2) if not omit or x != y]
        for offset in (0, m):
            s = k - m + omit
            for x, y in combinations(range(m), 2):
                delta = min(y - x, m + x - y)
                if 2 * delta <= s or (s % 2 and 2 * delta == m):
                    wheel.append((x + offset, y + offset))
        edges = [(i * n + x, i * n + y) for i in range(w) for x, y in wheel]
        for i, j in combinations(range(w), 2):
            if min(j - i, w - j + i) <= d:
                if j - i > d:
                    i, j = j, i
                edges.extend((i * n + x, j * n + m + x) for x in range(m))
            else:
                edges.extend((i * n + x, j * n + x) for x in range(n))
        assert set(Counter(i for e in edges for i in e).values()) == {k + l}
        assert _diameter(n * w, edges) <= 3
        assert _interval(n, k, w, l)[1] <= 3


def test_mod_four():
    for k in (*range(3, 90), 10**30 + 1, 10**30 + 4):
        value = 2 if k % 4 in (3, 0) else 3
        assert _interval(2 * k + 2, k, 3, 2) == (value, value)
    # Пример m=4 из §3.3. Связи между копиями меняют знак вершины.
    wheel = []
    for i in range(3):
        for sign in (0, 1):
            wheel.append((2 * i, 2 * ((i + 1) % 3) + sign))
            wheel.append((2 * i + 1, 6 + sign))
    edges = [(i + s, j + s) for s in (0, 8, 16) for i, j in wheel]
    edges.extend((a + x, b + (x ^ 1)) for a, b in combinations((0, 8, 16), 2) for x in range(8))
    assert _diameter(24, edges) == 2
    assert _interval(8, 3, 3, 1)[0] >= 3
    assert _interval(10, 3, 3, 2)[0] >= 3


@pytest.mark.parametrize(
    "r,seeds,kappa,g,n,missing",
    [
        (9, [(0, j) for j in range(1, 5)], 5, 4, 160, 43200),
        (14, [(0, 1, 3)], 7, 4, 84, 98784),
        (21, [(0, 1, 3, 7)], 13, 5, 260, 1597050),
        (30, [(0, 1, 3, 7, 12)], 19, 6, 570, 11696400),
    ],
)
def test_finite_packings(r, seeds, kappa, g, n, missing):
    t = len(seeds[0])
    blocks = [sorted((x + offset) % r for x in seed) for seed in seeds for offset in range(r)]
    pairs = [pair for block in blocks for pair in combinations(block, 2)]
    assert len(set(pairs)) == len(pairs)
    assert 3 * len(pairs) * (kappa * g) ** 2 == missing
    assert set(Counter(i for block in blocks for i in block).values()) == {n // (kappa * g)}

    # Для любой пары групп единственный центр, в каждом слое предыдущего
    # класса центры используют различные группы каждого данного блока.
    by_layer = [[] for _ in range(r)]
    for a, b in product(range(kappa), repeat=2):
        layer = a if b < kappa - t else kappa + 2 * (b - kappa + t) + int(a >= kappa - t)
        by_layer[layer].append([(b + a * i) % kappa for i in range(1, t + 1)])
    for centers in by_layer:
        assert len(blocks) * len(centers) <= n
        assert all(len(set(column)) == len(column) for column in zip(*centers))
    for i, j in combinations(range(t), 2):
        assert len({(z[i], z[j]) for centers in by_layer for z in centers}) == kappa**2
    assert _interval(n, n - 1, 3 * r, 3 * r - t) == (2, 2)
    assert not _cyclic_packing(n - 1, 3 * r, t - 1)
    assert _interval(n, 3, 3 * r, 3 * r - t)[0] >= 3


def test_growing_blocks_and_deficit():
    # Набор 0,1,3,7,15,31 требует r≥63, множитель κ=47 взаимно прост с 6!.
    n = 6 * 47 * 10
    assert _cyclic_packing(n, 3 * 63 + 1, 5)
    assert not _cyclic_packing(n, 3 * 62, 5)
    assert not _cyclic_packing(n, 3 * 63, 10**100)
    assert not _cyclic_packing(6 * 45 * 10, 3 * 63, 5)
    assert _interval(8, 7, 4, 2) == (3, 3)  # Даже при полных слоях.
    assert _interval(4, 3, 6, 1)[0] >= 4
    assert _interval(20, 4, 2, 2)[0] >= 3  # Наивный подсчёт даёт равенство.


def test_odd_dense_matching():
    for n in range(7, 40, 2):
        u = n // 4
        a, b, c, d = [list(range(i * u, i * u + u)) for i in range(4)]
        z, x, y = 4 * u, 4 * u + 1, 4 * u + 2
        edges = [*product(a, b), *product(b, c), *product(c, d), *combinations(a, 2), *combinations(d, 2)]
        edges.extend((z, i) for i in a + d)
        order = [z] + [v for pair in zip(a, b) for v in pair] + [v for pair in zip(c, d) for v in pair]
        if n % 4 == 3:
            edges.extend([(x, y), (x, z), (y, z), *zip(a, c), *zip(b, d)])
            edges.extend((x, i) for i in a + d)
            edges.extend((y, i) for i in b + c)
            order.insert(2 * u + 1, y)
            order.insert(1, x)
        k = 2 * u + 2 * (n % 4 == 3)
        assert set(Counter(i for edge in edges for i in edge).values()) == {k}
        assert set(order) == set(range(n))
        assert all((i, j) in edges or (j, i) in edges for i, j in zip(order, order[1:] + order[:1]))
        pi = c + a + d + b + list(range(z, n))
        pair = edges + [(i + n, j + n) for i, j in edges] + [(i, n + v) for i, v in enumerate(pi)]
        assert _diameter(2 * n, pair) == 2
        assert _interval(n, k, 2, 1) == (2, 2)
        assert _interval(n, k, 4, 4) == (2, 2)


def test_circulant_bound_and_consistency():
    for n in range(4, 32):
        for k in range(2, n):
            if k * n % 2:
                continue
            edges = [(i, (i + s) % n) for i in range(n) for s in range(1, k // 2 + 1)]
            if k % 2:
                edges.extend((i, i + n // 2) for i in range(n // 2))
            assert _diameter(n, edges) == _ring(n, k)
    for n in range(4, 20):
        for k in range(3, n):
            if k * n % 2:
                continue
            for w in range(2, 9):
                for l in range(1, n * (w - 1) + 1):
                    if n * w * l % 2 == 0:
                        _interval(n, k, w, l)
