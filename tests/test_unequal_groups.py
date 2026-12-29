"""Независимая проверка явных оснований и переходов при L=1."""

from itertools import combinations, product

from engine import layer_blocks, rules, unequal_groups


def _check(n, k, w, h, e):
    assert not unequal_groups.impossible(n, k, w)
    # Собираем граф без engine.verify и обходим его из каждой вершины.
    base = [{(v - 1) % n, (v + 1) % n} for v in range(n)]
    for x, y in h:
        assert 0 <= x < y < n and y not in base[x]
        base[x].add(y)
        base[y].add(x)
    for x, row in enumerate(base):
        assert len(row) == k
        assert len(row | {x} | set().union(*(base[v] for v in row))) == n
    graph = [{i * n + v for v in row} for i in range(w) for row in base]
    for x, y in e:
        assert 0 <= x < y < n * w and x // n != y // n
        graph[x].add(y)
        graph[y].add(x)
    assert len(e) * 2 == n * w and all(len(row) == k + 1 for row in graph)
    for x, row in enumerate(graph):
        two = row | {x} | set().union(*(graph[v] for v in row))
        assert len(two) < n * w
        assert len(two | set().union(*(graph[v] for v in two))) == n * w


def test_cycle():
    for m in range(3, 14):
        for s in range(3, 18):
            for extra in (0, m // 2, m - 1):
                order = unequal_groups._cycle(m, s, extra)
                assert sorted(order) == list(range(m * s + extra))
                for u, v in zip(order, order[1:] + order[:1]):
                    i, x = divmod(u, s) if u < m * s else (u - m * s, (u - m * s) % s)
                    j, y = divmod(v, s) if v < m * s else (v - m * s, (v - m * s) % s)
                    if i == j:
                        assert x == y and v >= m * s
                    else:
                        assert (x + y) % s in (0, 1)


def test_bipartite():
    for n in range(12, 25):
        for k in range((n + 1) // 2, n):
            if k * n % 2:
                continue
            h, left, right = unequal_groups.bipartite(n, k)
            assert min(len(left), len(right)) >= 6
            assert sorted(left + right) == list(range(n))
            edges = {frozenset(edge) for edge in h}
            edges.update(frozenset((i, (i + 1) % n)) for i in range(n))
            assert all(frozenset((x, y)) in edges for x in left for y in right)
            e = unequal_groups.construct(n, k, 4, h)
            _check(n, k, 4, h, e)


def test_fixed_split():
    # В дополнении четыре компоненты размеров 5,4,3,4.
    # Первые две дают 9, но существует точная разбивка на 8+8.
    n = 16
    order = [0, 4, 8, 12, 2, 1, 5, 9, 13, 3, 7, 15, 6, 10, 14, 11]
    groups = (order[:5], order[5:9], order[9:12], order[12:])
    missing = {frozenset((x, y)) for g in groups for x, y in zip(g, g[1:] + g[:1])}
    assert all(frozenset((x, (x + 1) % n)) not in missing for x in range(n))
    h = tuple(
        (x, y)
        for x, y in combinations(range(n), 2)
        if 1 < y - x < n - 1 and frozenset((x, y)) not in missing
    )
    assert list(map(len, unequal_groups.split(n, n - 3, h, 8))) == [8, 8]
    _check(n, n - 3, 5, h, unequal_groups.construct(n, n - 3, 5, h))
    # Связное дополнение из одного цикла этого же порядка.
    h = tuple((x, y) for x, y in combinations(range(n), 2) if y - x not in (1, 3, n - 3, n - 1))
    assert unequal_groups.split(n, n - 3, h, 8) is None


def test_equal_groups():
    for m in range(3, 7):
        for s in range(3, 14):
            a = unequal_groups._cover(s, s)
            assert a[:2] == (0, 1) and len({(x - y) % s for x in a for y in a}) == s
            n = m * s
            for k in sorted({(m - 1) * len(a), (m - 1) * len(a) + 1, n - 2}):
                if k * n % 2 or k >= n - 1:
                    continue
                h, e = unequal_groups.candidate(n, k, m + 1)
                _check(n, k, m + 1, h, e)


def test_multiplier():
    for t in range(3, 16):
        s = t * t - 1
        m = 5
        k = (m - 1) * t + 2 * (s // (2 * t))
        h, factor, repair = unequal_groups._multiplier(m, s, k)
        assert h == t and (m - 1) * h + 2 * len(repair) == k
        assert len({(x - factor * y) % s for x in range(h) for y in range(h)}) == s
        if t <= 4:
            _check(m * s, k, m + 1, *unequal_groups.candidate(m * s, k, m + 1))


def test_binary():
    # Включает исключительную схему знаков для шести групп.
    for m in range(5, 10):
        for s in (4, 6):
            n = m * s
            for k in range((m - 1) * (s // 2) + 1, n // 2):
                _check(n, k, m + 1, *unequal_groups._binary(n, k, m + 1))


def test_open_cases():
    # Открытые точки из отложенной выборки 15a96db.
    cases = [
        (16, 8, 4),
        (24, 10, 5),
        (50, 22, 6),
        (57, 12, 4),
        (54, 26, 6),
        (60, 31, 8),
        (36, 18, 9),
        (55, 28, 8),
        (44, 27, 11),
        (62, 20, 4),
        (62, 29, 8),
        (44, 20, 9),
        (37, 32, 12),
        (40, 14, 6),
        (44, 23, 7),
        (59, 26, 6),
        (38, 23, 9),
    ]
    for n, k, w in cases:
        assert layer_blocks.candidate(n, k, w) is None
        h, e = unequal_groups.candidate(n, k, w)
        _check(n, k, w, h, e)
    assert unequal_groups.candidate(12, 5, 3) is None
    assert unequal_groups.candidate(44, 4, 6) is None
    assert unequal_groups.candidate(16, 15, 4) is None


def test_impossible():
    # На всём диапазоне усиливает прежнее условие, не отсекает решения.
    wins = 0
    for n in range(9, 49):
        for w in range(4, n // 2 + 2):
            for k in range(3, n - 1):
                if n * w % 2 or n * k % 2:
                    continue
                old = not any(rules.group_possible(n, k, w, s) for s in range(2, n // (w - 1) + 1))
                new = unequal_groups.impossible(n, k, w)
                assert not old or new
                if new:
                    wins += int(not old)
                    assert layer_blocks.candidate(n, k, w) is None
                    assert unequal_groups.candidate(n, k, w) is None
    assert wins > 0
    assert not unequal_groups.impossible(56, 12, 5)


def _diameters(n, k, layers, h, e):
    diameters = []
    for w in (1, layers):
        graph = [set() for _ in range(w * n)]

        def edge(u, v):
            graph[u].add(v)
            graph[v].add(u)

        for i in range(w):
            for x in range(n):
                edge(i * n + x, i * n + (x + 1) % n)
            for x, y in h:
                edge(i * n + x, i * n + y)
        if w > 1:
            for u, v in e:
                assert u // n != v // n
                edge(u, v)
        assert all(len(row) == k + (w > 1) for row in graph)
        # Одновременный обход из всех вершин. Для каждой сохраняем
        # битовую маску всех вершин на расстоянии не более diameter.
        reached = [1 << x for x in range(len(graph))]
        full = (1 << len(graph)) - 1
        diameter = 0
        while any(row != full for row in reached):
            nxt = reached.copy()
            for x, row in enumerate(graph):
                for y in row:
                    nxt[x] |= reached[y]
            assert reached != nxt
            reached = nxt
            diameter += 1
        diameters.append(diameter)
    return tuple(diameters)


def test_four():
    assert rules.group_possible(48, 7, 4, 16)
    assert unequal_groups.impossible(48, 7, 4)
    h, e = unequal_groups.four_candidate(48, 7, 4)
    assert unequal_groups.four_candidate(48, 7, 5) is None
    assert _diameters(48, 7, 4, h, e) == (3, 4)


def test_square():
    for m, r in ((5, 3), (6, 3), (6, 4), (7, 4)):
        n, k, w = m * r * r, (m - 1) * r, m + 1
        assert unequal_groups.square_impossible(n, k, w)
        assert not unequal_groups.impossible(n, k, w)
        assert _diameters(n, k, w, *unequal_groups.four_candidate(n, k, w)) == (2, 4)
    # При r=2 исключительная конструкция (16,6,5) достигает трёх.
    assert not unequal_groups.square_impossible(16, 6, 5)
    # При r=4 используем поле из четырёх элементов.
    assert _diameters(64, 12, 5, *unequal_groups.four_candidate(64, 12, 5)) == (2, 4)


def test_square_needs_optimal_base():
    for r in (3, 5, 7, 9):
        m = (r + 3) // 2
        args = m * r * r, (m - 1) * r, m + 1
        assert unequal_groups.square_impossible(*args)
        assert not unequal_groups.impossible(*args)
        assert _diameters(*args, *unequal_groups.four_candidate(*args)) == (2, 4)
        assert _diameters(*args, *unequal_groups.nonoptimal_candidate(*args)) == (3, 3)
    assert unequal_groups.nonoptimal_candidate(2025, 120, 10) is None  # r=15
    assert unequal_groups.nonoptimal_candidate(45, 12, 6) is None  # лишние группы


def test_field_nine():
    add, mul = unequal_groups._field(9)
    assert add[1][2] == 0 and mul[3][3] == 2
    for x in range(9):
        assert add[x][0] == mul[x][1] == x
        assert sorted(add[x]) == list(range(9))
        if x:
            assert sorted(mul[x]) == list(range(9))
    for x, y, z in product(range(9), repeat=3):
        assert add[x][y] == add[y][x]
        assert mul[x][y] == mul[y][x]
        assert add[add[x][y]][z] == add[x][add[y][z]]
        assert mul[mul[x][y]][z] == mul[x][mul[y][z]]
        assert mul[x][add[y][z]] == add[mul[x][y]][mul[x][z]]
