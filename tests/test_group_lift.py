"""Проверка построения без предположений о внутренней нумерации вершин."""

from itertools import product

from engine import group_lift, unequal_groups


def _check(m, r):
    n, k, w = m * r * r, (m - 1) * r, m + 1
    assert unequal_groups.square_impossible(n, k, w)
    assert not unequal_groups.impossible(n, k, w)
    h, e = group_lift.candidate(n, k, w)
    adj = [{x, (x + 1) % n, (x - 1) % n} for x in range(n)]
    for x, y in h:
        assert 0 <= x < y < n and y not in adj[x]
        adj[x].add(y)
        adj[y].add(x)
    assert all(len(row) == k + 1 for row in adj)
    partner = [None] * (n * w)
    for x, y in e:
        assert 0 <= x < y < n * w and x // n != y // n
        assert partner[x] is None and partner[y] is None
        partner[x], partner[y] = y, x
    assert None not in partner

    # Битовый обход основания. Хотя бы одна пара требует три шага.
    full = (1 << n) - 1
    one = [sum(1 << x for x in row) for row in adj]
    two = []
    for row in adj:
        mask = 0
        for y in row:
            mask |= one[y]
        two.append(mask)
    assert min(two) < full
    # Обе конструкции достигают верхней границы §9.6 для числа
    # дальних пар H. Подсчёт по стартам учитывает каждую пару дважды.
    assert sum(n - row.bit_count() for row in two) == m * r * r * (r * r - 1) // 2
    for row in adj:
        mask = 0
        for y in row:
            mask |= two[y]
        assert mask == full

    # Для каждого старта проверяем пути с одним переходом в любой
    # позиции. Не используем формулы для групп и их соответствия.
    all_layers = (1 << (n * w)) - 1
    for layer in range(w):
        ends = partner[layer * n : (layer + 1) * n]
        ports = [divmod(x, n) for x in ends]
        near = [sum(1 << ends[z] for z in row) for row in adj]
        for x in range(n):
            seen = full << (layer * n)
            target, y = ports[x]
            seen |= two[y] << (target * n)
            for z in adj[x]:
                target, y = ports[z]
                seen |= one[y] << (target * n)
                seen |= near[z]
            assert seen == all_layers


def test_primes():
    for m, r in ((3, 3), (6, 3), (4, 5), (7, 5), (5, 7), (8, 7)):
        _check(m, r)


def test_powers():
    # m=3,4,5 при r=9 выходят за пределы схемы над полем F₉.
    for m in range(3, 7):
        _check(m, 9)
    _check(3, 27)


def test_ring_arithmetic():
    ring = group_lift._Ring(3, 3)
    # Независимый расчёт tXY по явной формуле в F₃[t]/(t³).
    for x, y in product(range(27), repeat=2):
        a, b = x % 3, x // 3 % 3
        c, d = y % 3, y // 3 % 3
        assert ring.shifted[x][y] == 3 * (a * c % 3) + 9 * ((a * d + b * c) % 3)
        assert ring.add[x][ring.neg[x]] == 0


def test_rejections():
    for m, r in ((3, 5), (4, 7), (3, 25), (4, 15), (3, 2), (3, 4), (2, 9)):
        assert group_lift.candidate(m * r * r, (m - 1) * r, m + 1) is None
    assert group_lift.candidate(244, 18, 4) is None
    assert group_lift.candidate(243, 19, 4) is None


def test_even():
    for m, r in ((4, 4), (6, 4), (8, 4), (6, 8), (8, 8)):
        _check(m, r)
    for m, r in ((5, 4), (4, 8), (6, 6)):
        assert group_lift.candidate(m * r * r, (m - 1) * r, m + 1) is None


def test_binary_field():
    for r in (4, 8, 16):
        add, mul = group_lift._binary_field(r)
        for a in range(1, r):
            assert sorted(mul[a]) == list(range(r))
        for a, b, c in product(range(r), repeat=3):
            assert add[a][a] == 0 and mul[a][1] == a
            assert mul[a][b] == mul[b][a]
            assert mul[a][mul[b][c]] == mul[mul[a][b]][c]
            assert mul[a][add[b][c]] == add[mul[a][b]][mul[a][c]]


def test_optimal():
    fields = ((4, 4), (5, 4), (4, 8), (5, 8), (6, 8), (4, 9), (5, 9), (4, 16))
    projective = ((4, 6), (5, 6), (4, 10), (5, 10), (4, 12), (4, 14), (5, 14))
    for m, r in fields + projective + ((3, 4), (3, 5), (3, 8), (3, 9), (3, 16)):
        n, k, w = m * r * r, (m - 1) * r, m + 1
        assert unequal_groups.square_impossible(n, k, w)
        if m == 3:
            assert group_lift.optimal(n, k, w) is None
            h, e = unequal_groups.four_candidate(n, k, w)
        else:
            h, e = group_lift.optimal(n, k, w)
        adj = [{x, (x + 1) % n, (x - 1) % n} for x in range(n)]
        for x, y in h:
            assert 0 <= x < y < n and y not in adj[x]
            adj[x].add(y)
            adj[y].add(x)
        assert all(len(row) == k + 1 for row in adj)
        assert all(len(set().union(*(adj[z] for z in row))) == n for row in adj)
        partner = [None] * (n * w)
        for x, y in e:
            assert 0 <= x < y < n * w and x // n != y // n
            assert partner[x] is None and partner[y] is None
            partner[x], partner[y] = y, x
        assert None not in partner
        # До каждого целевого слоя можно выйти за ≤2 шага из любой
        # вершины. Внутри слоя остаётся ≤2 шага по проверке выше.
        for i in range(w):
            target = [x // n for x in partner[i * n : (i + 1) * n]]
            assert all(len({target[x] for x in row}) == m for row in adj)
    for m, r in ((5, 17), (4, 27)):
        assert group_lift.optimal(m * r * r, (m - 1) * r, m + 1) is None
