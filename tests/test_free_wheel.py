"""Независимая проверка рёбер и расстояний без функций графа GRE."""

from collections import deque

import pytest

from engine import free_wheel as wheel
from engine.free_model import Spec


def _check(n, k, chords):
    rows = [{(x - 1) % n, (x + 1) % n} for x in range(n)]
    for x, y in chords:
        assert 0 <= x < y < n and y not in rows[x]
        rows[x].add(y)
        rows[y].add(x)
    assert all(len(row) == k for row in rows)
    return rows


def _diameter(rows, sources=None):
    n = len(rows)
    diameter = 0
    for start in range(n) if sources is None else sources:
        dist = [-1] * n
        dist[start] = 0
        queue = deque([start])
        while queue:
            u = queue.popleft()
            for v in rows[u]:
                if dist[v] < 0:
                    queue.append(v)
                    dist[v] = dist[u] + 1
        assert min(dist) == 0
        diameter = max(diameter, max(dist))
    return diameter


def _bounds(n, k):
    bounds = wheel.wheel_bounds(Spec(n, k))
    return max(b.lo or 1 for b in bounds), min(b.hi for b in bounds if b.hi)


def test_binary():
    for m in range(3, 83):
        n = 2 * m
        rows = _check(n, 3, wheel.binary_chords(n))
        t = m - (m % 2 == 0)
        for i in range(m):
            # Проверка обоих переходов через вершину O_{2i mod t}.
            mid = 2 * (2 * i % t) + 1
            assert mid in rows[2 * i]
            assert all(y % 2 for y in rows[2 * i])
            assert {(2 * i + e) % t for e in (0, 1)} <= {j // 2 % t for j in rows[mid]}
        d = _diameter(rows)
        assert d <= wheel._binary(n) == 2 * (t - 1).bit_length() + 2
        if n in (6, 8, 22):
            assert d == {6: 2, 8: 3, 22: 5}[n]
    # Диаметр двоичного колеса не всегда минимален.
    assert _bounds(8, 3) == (2, 2)
    assert _bounds(22, 3) == (4, 4)
    for n in (4, 5, 11):
        with pytest.raises(ValueError):
            wheel.binary_chords(n)


def test_small_and_catalog():
    for n, diameter in ((4, 1), (6, 2), (8, 2), (10, 3), (12, 3), (14, 3)):
        assert _bounds(n, 3) == (diameter, diameter)
        assert _diameter(_check(n, 3, wheel.wheel_chords(n, 3))) == diameter
    assert _bounds(36, 3) == (4, 4)
    assert _bounds(66, 3)[1] == 6
    assert _bounds(106, 3)[1] == 7


def test_catalog_witnesses():
    native = pytest.importorskip("engine._native")
    for k, orders in (
        (3, [*range(16, 133, 2), 192, 196, 200, 208]),
        (4, range(6, 16)),
        (5, range(8, 25, 2)),
    ):
        for n in orders:
            result = native.search(n, k, 1, 0, (), (), 0, 0, 0, 42, b"", {"steps": 0})
            d = _diameter(_check(n, k, result["chords"]))
            assert _bounds(n, k)[1] == d


def test_radix():
    for k in range(3, 19):
        for n in range(k + 1, 98):
            if k * n % 2:
                continue
            d = wheel._radix(n, k)
            assert wheel._capacity(k, d) >= n
            if d > 1:
                assert wheel._capacity(k, d - 1) < n
            rows = _check(n, k, wheel._radix_chords(n, k))
            # У циркулянта сдвиги всех вершин совпадают.
            assert all({(v - i) % n for v in row} == rows[0] for i, row in enumerate(rows))
            assert _diameter(rows, [0]) <= d


def test_rulers():
    for k in range(6, 35):
        for odd in range(2 - k % 2):
            m = (k + 1) ** 2 // 4 - 1
            assert not wheel._ruler_width(2 * m + odd + 2, k)
            for x in sorted({k, k + 1, (m + k) // 2, m - 1, m}):
                n = 2 * x + odd
                assert wheel._ruler_width(n, k)
                assert _bounds(n, k) == (2, 2)
                rows = _check(n, k, wheel.wheel_chords(n, k))
                full = (1 << n) - 1
                bits = [sum(1 << x for x in row) for row in rows]
                for i, row in enumerate(rows):
                    reached = bits[i]
                    for x in row:
                        reached |= bits[x]
                    assert reached == full


def test_wichmann():
    # Check every successful arithmetic test near the old frontier.
    for k in range(7, 37):
        for m in range((k + 1) ** 2 // 4, k * (k - 1) // 2 + 1):
            params = wheel._wichmann(2 * m, k)
            if params is None:
                continue
            marks = wheel._wichmann_marks(m, k, *params)
            assert len(marks) == k and marks == sorted(set(marks))
            assert {x - y for x in marks for y in marks} == set(range(-m, m + 1))


@pytest.mark.parametrize(
    "n,k", [(44, 8), (45, 8), (58, 9), (72, 10), (73, 10), (158, 15), (225, 18), (276, 20)]
)
def test_wichmann_witness(n, k):
    assert not wheel._ruler_width(n, k)
    assert _bounds(n, k) == (2, 2)
    assert _diameter(_check(n, k, wheel.wheel_chords(n, k))) == 2


def test_strict_moore():
    for k in (3, 7, 57):
        assert wheel._strict_moore(k * k + 1, k) is None
    for k in (4, 6, 16, 30, 50, 100):
        assert wheel._strict_moore(k * k + 1, k).lo == 3
        assert wheel._strict_moore(k * k, k).lo == 3
        assert bool(wheel._strict_moore(k * k - 1, k)) == (6 <= k <= 50)
        assert wheel._strict_moore(k * k - 2, k) is None
    for k in (3, 4, 5, 7, 12, 100):
        n = k * k + 1
        for depth in range(3, 14):
            n += k * (k - 1) ** (depth - 1)
            assert wheel._strict_moore(n, k).lo == depth + 1
            assert wheel._strict_moore(n - k, k) is None
            assert wheel._strict_moore(n + k, k) is None


def test_binary_completion():
    """Достраиваем по одному паросочетанию и проверяем вставку общей вершины."""
    for m in range(4, 17):
        edges = wheel.binary_chords(2 * m)
        graph = _check(2 * m, 3, edges)
        for k in range(4, m + 1):
            pairs = {}

            def match(x, seen):
                for y in range(1, 2 * m, 2):
                    if y in graph[x] or y in seen:
                        continue
                    seen.add(y)
                    if y not in pairs or match(pairs[y], seen):
                        pairs[y] = x
                        return True
                return False

            for x in range(0, 2 * m, 2):
                assert match(x, set())
            new = [tuple(sorted(xy)) for xy in pairs.items()]
            edges.extend(new)
            graph = _check(2 * m, k, edges)
            assert _diameter(graph) <= wheel._binary(2 * m)
            if not k % 2:
                marked = {(x, y) for x, y in new if x > 0 and y < 2 * m - 1}
                chosen = sorted(marked)[: k // 2 - 1]
                odd = [edge for edge in edges if edge not in chosen]
                odd.extend((x, 2 * m) for pair in chosen for x in pair)
                assert _diameter(_check(2 * m + 1, k, odd)) <= wheel._binary(2 * m + 1)


def test_de_bruijn_completion():
    """Явно выполняем добор, включая обмены при невозможности прямого добавления."""
    exchanges = 0
    for n, k in ((56, 7), (58, 7), (72, 8), (73, 8), (91, 10), (110, 9), (257, 16)):
        b = max(j for j in range(2, k) if (n - k) * (k - 2 * j - 2) >= k * k)
        rows = [{(x - 1) % n, (x + 1) % n} for x in range(n)]
        for x in range(n):
            for i in range(b):
                y = (b * x + i) % n
                if x != y:
                    rows[x].add(y)
                    rows[y].add(x)
        assert _diameter(rows) <= wheel._de_bruijn(n, k)
        original = [row.copy() for row in rows]
        while True:
            needs = [x for x in range(n) for _ in range(k - len(rows[x]))]
            if not needs:
                break
            x, y = needs[:2]
            if any(z != x and z not in rows[x] for z in needs):
                y = next(z for z in needs if z != x and z not in rows[x])
                rows[x].add(y)
                rows[y].add(x)
                continue
            u, v = next(
                (i, j)
                for i in range(n)
                if i != x and i not in rows[x]
                for j in rows[i] - original[i]
                if j != y and j not in rows[y]
            )
            exchanges += 1
            rows[u].remove(v)
            rows[v].remove(u)
            rows[x].add(u)
            rows[u].add(x)
            rows[y].add(v)
            rows[v].add(y)
        chords = [(x, y) for x, row in enumerate(rows) for y in row if 1 < y - x < n - 1]
        assert _diameter(_check(n, k, chords)) <= wheel._de_bruijn(n, k)
    assert exchanges


def test_large_parameters():
    with pytest.raises(ValueError):
        wheel.wheel_bounds(Spec(8, 3, 2, 1))
    n = 2**1000
    assert _bounds(n, 3)[1] == 2000
    assert _bounds(n + 1, 4)[1] == 2002
    assert _bounds(n, 20)[1] < 400
    assert _bounds(n, 2**501) == (2, 2)
    for n, k in [(9, 3), (6, 6), (7, 2)]:
        with pytest.raises(ValueError):
            wheel.wheel_chords(n, k)


def test_clique_family():
    # Every small D≤3 prediction is tested on its complete witness by BFS.
    for k in range(4, 10):
        for n in range(k * k - 1, 4 * (k + 1) ** 3 // 27 + k + 2):
            if k * n % 2 or not wheel._clique_count(n, k):
                continue
            rows = _check(n, k, wheel.wheel_chords(n, k))
            assert _diameter(rows) == 3
            assert _bounds(n, k)[1] == 3
    for k in range(6, 70):
        t = 2 * (k + 1) // 3
        h = t * (k + 1 - t) + 1
        assert wheel._clique_count(t * h, k) == h
        assert _bounds(t * h, k)[1] == 3
        # No largest clique can supply h−1 endpoints above this threshold.
        limit = max(u * (u * (k + 1 - u) + 1) for u in range(2, k + 1))
        assert not wheel._clique_count(limit + 1, k)


def test_clique_upper_boundary():
    for k in (6, 9, 12):
        t = 2 * (k + 1) // 3
        n = t * (t * (k + 1 - t) + 1)
        assert _diameter(_check(n, k, wheel.wheel_chords(n, k))) == 3


def test_singer_certificates():
    for q in wheel._SINGER:
        marks = wheel._singer_marks(q)
        n = q * q + q + 1
        assert marks[:2] == [0, 1] and len(marks) == q + 1
        assert {(x - y) % n for x in marks for y in marks} == set(range(n))
    # Теорема применима и вне таблицы явных конструкций.
    q = 2**16
    n = q * q + q + 1
    assert wheel._singer_order(n, q + 2) == q
    assert _bounds(n, q + 2) == (2, 2)


def test_singer_copies():
    from engine.free_witness import check_graph

    for q, k, extra in (
        (5, 6, 0),
        (7, 8, 0),
        (8, 10, 0),
        (9, 11, 1),
        (11, 14, 2),
        (13, 16, 13),
        (16, 19, 17),
        (17, 21, 19),
        (23, 28, 48),
        (31, 36, 63),
    ):
        n = q * q + q + 1 + extra
        assert wheel._singer_order(n, k) == q
        assert _bounds(n, k) == (2, 2)
        edges = wheel._singer_chords(n, k, q) + [(x, (x + 1) % n) for x in range(n)]
        assert check_graph(Spec(n, k), edges) == 2


def test_modular_certificates():
    from engine.free_witness import check_graph

    for n, marks in wheel._BASES.items():
        assert sorted(set(marks)) == list(marks)
        assert 0 <= marks[0] < marks[-1] < n
        assert {(x - y) % n for x in marks for y in marks} == set(range(n))
        sums = {(2 * x if n % 2 else x) % n for x in marks}
        if n % 2:
            assert marks[:2] == (0, 1)
        else:
            assert {1, 3} <= sums
        roots = [i for i in range(n) if 2 * i % n in sums]
        assert len(roots) % 2 == 0
        assert all((u + v) % n not in sums for u, v in zip(roots[::2], roots[1::2]))
        for k in (len(marks), len(marks) + 2):
            assert wheel._modular(n, k) == marks
            assert _bounds(n, k) == (2, 2)
            edges = wheel._modular_chords(n, k, marks) + [(i, (i + 1) % n) for i in range(n)]
            assert check_graph(Spec(n, k), edges) == 2


def test_cluster_construction():
    from engine.free_clusters import cluster_chords, cluster_plan
    from engine.free_witness import check_graph

    for k in range(6, 17):
        t = 2 * ((k + 1) // 3)
        r = k + 1 - t
        count = r * (t + 2)
        for delta in range(count + 1):
            n = count * t - delta
            if (n * k) % 2 or t < r + 1 or (delta == 1 and t > r + 1):
                assert cluster_plan(n, k) is None
                continue
            assert cluster_plan(n, k) == (r, t, t // 2 + 1, delta)
            chords = cluster_chords(n, k)
            rows = _check(n, k, chords)
            edges = chords + [(i, (i + 1) % n) for i in range(n)]
            assert check_graph(Spec(n, k), edges) == 3
            if n <= 128 or delta in (0, 1, 2, count // 2, count):
                assert _diameter(rows) == 3
            assert _bounds(n, k)[1] <= 3
