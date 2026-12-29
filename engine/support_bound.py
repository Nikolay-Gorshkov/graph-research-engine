"""Ограничения на поддержку переходов при L=1, см. docs/layer_support.md."""

from functools import lru_cache
from itertools import combinations


def _good(deficit, missing):
    """Верхняя оценка числа вершин, видящих все обязательные группы, кроме своей."""
    return 2 * deficit if deficit >= missing else 0


def _inactive(size, deficit, missing):
    """Нижняя оценка числа слоёв без соседа внутри рассматриваемой части."""
    if size <= 2 * deficit:
        return 0
    return size if deficit <= missing else size - 2 * deficit


def _side(n, missing, mu, p):
    """Выдаёт допустимые параметры стороны для перекрёстного ограничения."""
    e = n - 2 * mu
    if 2 * p <= e:
        # Активные слои не обязательны, поэтому ограничений на другую сторону нет.
        yield 0, 0, 0, 0
        return
    if p <= missing:
        return
    # Активные слои распадаются на полный стык размеров p−x и p−y.
    for x in range(min(e // 2, p - 1) + 1):
        for y in range(max(x, p - mu + 1 - x), min(e - x, p - 1) + 1):
            left, right = p - x, p - y
            # В левой части уже занято N−y мест на внешние группы, в правой N−x.
            l0 = _inactive(left, y, missing)
            r0 = _inactive(right, x, missing)
            gl = _good(y, missing)
            gr = _good(x, missing)
            if left * r0 > left * gl + r0 * gr:
                continue
            if right * l0 > right * gr + l0 * gl:
                continue
            # Учитываем объединение двух наборов переходов, не дублируя
            # обязательство для пары неактивных концов.
            if left * right - (left - l0) * (right - r0) > left * gl + right * gr:
                continue
            # Внутренние переходы активных слоёв расходуют тот же запас мест.
            surplus = max(x * y, 2 * x * (y - x))
            if left * right > 2 * (y * left + x * right) + surplus:
                continue
            spare = 2 * (y * left + x * right + x * y) - left * right
            yield y - x, r0, x, spare


def _two(n, missing, mu):
    """Проверяет разбиения носителя на две части по избытку над размером μ."""
    for q in range(1, (n - mu) // 2 + 1):
        p = n - mu - q
        small = None
        for gap, size, x, spare in _side(n, missing, mu, p):
            if small is None:
                small = tuple(_side(n, missing, mu, q))
                if not small:
                    break
            for other, count, y, limit in small:
                if count * (gap - 3 * y) <= spare and size * (other - 3 * x) <= limit:
                    return True
    return False


def _three(n, missing, mu):
    """Считает доступные пары меток при трёх компонентах дополнения."""
    e = n - 2 * mu
    for x in range(e // 3 + 1):
        for y in range(x, (e - x) // 2 + 1):
            extra = (x, y, e - x - y)
            # Учитываем по одному разу каждую пару меток в каждой компоненте.
            needed = 0
            available = []
            by_part = []
            for i, z in enumerate(extra):
                a = mu + z
                free = a if z <= missing else max(1, a - 2 * z)
                b, c = (mu + u for j, u in enumerate(extra) if j != i)
                gap = max(0, missing * free * (n - 4 * z) - 2 * b * c)
                by_part.append(gap)
                needed += gap
                available.append(missing * a * _good(z, missing))
            if needed <= sum(available) and all(
                need + limit <= sum(available) for need, limit in zip(by_part, available)
            ):
                return True
    return False


@lru_cache(maxsize=1024)
def four_possible(n, k, w):
    """Возвращает False при доказанной невозможности диаметра до четырёх для L=1.

    @param n Число вершин в каждом слое.
    @param k Степень внутри слоя.
    @param w Число слоёв.
    """
    missing = n - 1 - k
    if not missing or 3 * w <= 4 * n:
        return True
    if 2 * w > 3 * n:
        return False
    if missing == 1:
        return True
    mu = w - n
    e = n - 2 * mu
    if 31 * w >= 45 * n:
        return False
    if n > 128:
        return True
    return _two(n, missing, mu) or (9 * mu**2 <= 21 * mu * e + 2 * e**2 and _three(n, missing, mu))


# Строки сдвигов для малых порядков вне линейной серии. Проверяемые условия
# включают перестановки, различные значения в разных строках и отсутствие
# пар обратных переходов между строками. См. docs/layer_support.md.
_EXTRA = {
    9: ((0,) * 9, (1,) * 9, (4,) * 9, (7,) * 9, (3, 3, 6) * 3),
    11: (
        (0,) * 11,
        (1, 1, 1, 1, 10, 1, 10, 1, 10, 1, 7),
        (5, 5, 5, 2, 5, 5, 8, 2, 5, 5, 8),
        (9, 3, 6, 6, 9, 6, 3, 3, 3, 9, 9),
    ),
    13: (
        (0,) * 13,
        (6, 12, 6, 8, 12, 8, 8, 6, 8, 6, 6, 12, 6),
        (4, 4, 9, 9, 9, 7, 4, 7, 9, 4, 9, 7, 9),
        (5, 2, 2, 5, 2, 2, 5, 1, 1, 5, 5, 2, 2),
        (11, 3, 11, 3, 3, 11, 3, 10, 3, 3, 11, 3, 3),
    ),
    17: (
        (0,) * 17,
        (7, 7, 4, 4, 4, 4, 4, 4, 4, 4, 1, 4, 4, 7, 1, 1, 4),
        (14, 14, 14, 5, 5, 5, 5, 5, 2, 2, 2, 2, 2, 2, 2, 2, 2),
        (15, 15, 15, 6, 3, 6, 6, 9, 3, 3, 3, 3, 3, 3, 3, 3, 3),
    ),
}


def _offsets(m, r):
    """Возвращает сдвиги в произвольной нечётной кратной трём серии и для малых порядков."""
    if m % 6 == 3 and m >= 3 * (r - 1):
        return tuple((max(0, 3 * i - 2),) * m for i in range(r))
    if m in _EXTRA and len(_EXTRA[m]) >= r:
        return _EXTRA[m][:r]
    return None


def _cycle(m, s):
    """Порядок частей и сдвиги для дополнения степени два."""
    if m < 2 or (m % 2 == 0 and s % 2):
        return None
    r = s + 1
    if s == 4 and m % 3 == 0:
        order, delta = (1, 2, 3, 4), (0, 0, 0, 1, 1)
    elif s == 5:
        order, delta = (1, 2, 3, 5, 4), (0, 0, 0, 1, 0, 1)
    elif s == 6:
        order, delta = (1, 2, 5, 3, 4, 6), (0, 0, 0, 1, 0, 0, 1)
    elif s == 7:
        order, delta = (1, 2, 3, 5, 4, 7, 6), (0, 0, 0, 0, 0, 0, 1, 0)
    elif s >= 8:
        order, delta = (1, s, 2, 3, s - 1, *range(4, s - 1)), (0,) * r
    else:
        return None
    # При вращении частей достаточно проверить исходную часть с индексом 0.
    near = {j: {order[h - 1], order[(h + 1) % s]} for h, j in enumerate(order)}
    for j in order:
        for c in near[j]:
            if (c - j) % r in near[-j % r] and (
                delta[j] + delta[c] - delta[-j] - delta[(c - j) % r]
            ) % m == 0:
                return None
            for b in near[c] - {j}:
                if (b - j) % r not in near[-j % r] or (c - j) % r not in near[(b - j) % r]:
                    continue
                total = (
                    delta[j]
                    + 2 * delta[c]
                    + delta[b]
                    + delta[-j]
                    + 2 * delta[(b - j) % r]
                    + delta[(c - j) % r]
                )
                if m % 3 or total % 3 == 0:
                    return None
    return order, tuple(tuple(delta[(j - i) % r] for j in range(r)) for i in range(r))


@lru_cache(maxsize=8)
def four_candidate(n, k, w):
    """Строит цилиндр минимального диаметра четыре или возвращает None вне серии.

    @param n Число вершин в каждом слое.
    @param k Степень внутри слоя.
    @param w Число слоёв.
    """
    m = w - n
    d = n - 1 - k
    if m <= 0 or n % m or d < 2 or n * k % 2:
        return None
    s = n // m
    if s < d + 1:
        return None
    cycle = _cycle(m, s) if d == 2 else None
    if cycle:
        order, delta = cycle
        columns = {j: h for h, j in enumerate(order)}
    else:
        offsets = _offsets(m, s + 1)
        if offsets is None:
            return None
        shifts = [(h - x) * ((m + 1) // 2) % m for row in offsets for x, h in enumerate(row)]

    def port(u, v):
        # В слое u метки разбиты по частям. В своей части меток нет.
        part, y = divmod(v, m)
        if cycle:
            i, x = divmod(u, m)
            a = columns[(part - i) % (s + 1)]
            factor = (m + 1) // 2 if m % 2 else a % 2
            return u * n + a * m + (y - delta[i][part] + x * factor) % m
        return u * n + (part - int(part > u // m)) * m + (y - shifts[u]) % m

    def missing(i, j):
        # Дополнение полного решения имеет степень s−1. Оставляем в нём
        # степень d, используя циркулянт и d сдвигов в двудольных компонентах.
        a, x = divmod(i, m)
        b, y = divmod(j, m)
        if a == b or (x + y) % m:
            return False
        if cycle:
            return b - a in (1, s - 1)
        if x == 0:
            return min(b - a, s - b + a) <= d // 2 or (d % 2 and 2 * (b - a) == s)
        return ((b - a if x < y else a - b) % s) <= d

    h = tuple((i, j) for i, j in combinations(range(n), 2) if 1 < j - i < n - 1 and not missing(i, j))
    edges = tuple((port(u, v), port(v, u)) for u, v in combinations(range(w), 2) if u // m != v // m)
    return h, edges
