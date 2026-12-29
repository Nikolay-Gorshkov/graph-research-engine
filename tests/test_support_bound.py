"""Проверки поддержки переходов без обращения к конструктору графа движка."""

from functools import lru_cache, reduce
from itertools import chain, combinations, product
from operator import or_

from engine.support_bound import _EXTRA, four_candidate, four_possible


def _check(n, k, w, candidate):
    """Расширяем все шары на один шаг синхронно, до покрытия либо четырёх шагов."""
    h, ext = candidate
    base = [set() for _ in range(n)]
    for i, j in chain(((i, (i + 1) % n) for i in range(n)), h):
        assert 0 <= i < n and 0 <= j < n and i != j
        assert j not in base[i]
        base[i].add(j)
        base[j].add(i)
    for i, row in enumerate(base):
        assert len(row) == k
        assert len({i}.union(row, *(base[j] for j in row))) == n
    adj = [[u * n + j for j in base[i]] for u, i in product(range(w), range(n))]
    for x, y in ext:
        assert 0 <= x < y < n * w and x // n != y // n
        adj[x].append(y)
        adj[y].append(x)
    assert all(len(row) == k + 1 for row in adj)
    balls = [1 << i for i in range(n * w)]
    for step in range(1, 5):
        balls = [reduce(or_, map(balls.__getitem__, row), balls[i]) for i, row in enumerate(adj)]
        if all(mask.bit_count() == n * w for mask in balls):
            assert step == 4
            return
    raise AssertionError((n, k, w))


def test_all_small_witnesses():
    cases = []
    for n in range(3, 64):
        for w in range(n + 1, 4096 // n + 1):
            if (w - n) > n // 3:
                break
            for k in range(2, n - 2):
                candidate = four_candidate(n, k, w)
                if candidate is None:
                    continue
                assert four_possible(n, k, w)
                cases.append((n, k, w))
                _check(n, k, w, candidate)
    assert len(cases) == 65
    assert (12, 9, 15) in cases
    assert (9, 6, 12) not in cases


def test_shift_certificates():
    for m, rows in _EXTRA.items():
        for row in rows:
            assert len(row) == m
            assert {(v - x) % m for x, v in enumerate(row)} == set(range(m))
        for u, v in combinations(rows, 2):
            assert set(u).isdisjoint(v)
            for x, y in product(range(m), repeat=2):
                assert (u[x] - 2 * x - y) % m or (v[y] - x - 2 * y) % m


@lru_cache(maxsize=256)
def _surplus(x, y):
    """Прямой перебор количеств активных слоёв в обеих частях."""
    values = []
    for a in range(2 * x + 1):
        for b in range(2 * y + 1):
            i = 2 * x * max(0, a - x)
            j = 2 * y * max(0, b - y)
            assert 2 * a * b - 2 * i - j <= 4 * x * y
            values.append(a * b - i - j)
    return max(values)


def _direct(n, k, w):
    """Перебираем размеры частей, без μ-порогов и замены размеров избытками."""
    d = n - 1 - k

    def capacity(used):
        return 2 * (n - used) if used <= k + 1 else 0

    def isolated(size, used):
        if 2 * (n - used) >= size:
            return 0
        return size if used >= k + 1 else size - 2 * (n - used)

    def partition(a, b):
        # Если все a слоёв без внутренних соседей, проверим бюджет повторов из b.
        if a <= n - a:
            yield (0, 0, n, 0)
            return
        if b > k:
            return
        for left in range(1, n - b + 1):
            # В дополнении на стороне a остаётся хотя бы один неактивный слой.
            for right in range(max(1, 2 * a - n - left), min(a - left - 1, n - b) + 1):
                u, v = b + right, b + left
                if isolated(left, u) * max(0, right - capacity(u)) > right * capacity(v):
                    continue
                if isolated(right, v) * max(0, left - capacity(v)) > left * capacity(u):
                    continue
                needed = isolated(left, u) * right + isolated(right, v) * (left - isolated(left, u))
                if needed > left * capacity(u) + right * capacity(v):
                    continue
                if left * right > 2 * (left * (n - u) + right * (n - v)) + _surplus(n - u, n - v):
                    continue
                if left >= right:
                    loss = 2 * (left * (n - u) + right * (n - v)) + 2 * (n - u) * (n - v) - left * right
                    yield (left - right, isolated(right, v), n - v, loss)

    for a in range(w - n + 1, n):
        for gap, r, x, spare in partition(a, w - a):
            for other, s, y, limit in partition(w - a, a):
                if (gap - 3 * y) * s <= spare and (other - 3 * x) * r <= limit:
                    return True

    for a in range(w - n, w):
        for b in range(w - n, w - a):
            c = w - a - b
            if c < w - n:
                continue
            demand, supply = [], []
            for x, y, z in ((a, b, c), (b, a, c), (c, b, a)):
                inactive = isolated(x, w - x)
                demand.append(max(0, d * inactive * (4 * (w - x) - 3 * n) - 2 * y * z))
                supply.append(d * x * capacity(w - x))
            if sum(demand) > sum(supply):
                continue
            if all(demand[i] <= supply[(i + 1) % 3] + supply[(i + 2) % 3] for i in range(3)):
                return True
    return False


def test_all_small_rejections():
    total = excluded = 0
    for n in range(6, 64):
        for w in range(4 * n // 3 + 1, (3 * n + 1) // 2):
            if n * w > 4096 or n * w % 2:
                continue
            for k in range(3, n - 2):
                if n * k % 2:
                    continue
                total += 1
                possible = four_possible(n, k, w)
                assert possible == _direct(n, k, w), (n, k, w)
                excluded += not possible
    assert (total, excluded) == (4206, 3467)


def test_large_and_boundary():
    for m in range(3, 200):
        assert not four_possible(2 * m, 2 * m - 3, 3 * m)
        assert four_possible(2 * m, 2 * m - 2, 3 * m)
        assert four_possible(2 * m, 2 * m - 1, 3 * m + 1)
        assert not four_possible(2 * m, 2 * m - 2, 3 * m + 1)
    assert four_possible(130, 127, 180)  # За пределами подробного перебора.
    assert not four_possible(130, 127, 193)
    assert four_candidate(12, 9, 16) is None
