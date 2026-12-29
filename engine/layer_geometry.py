"""Регулярные графы слоёв для полных оснований при L=1. См. docs/layer_geometry.md."""

from itertools import accumulate, product
from math import isqrt


def _brown(q):
    """Полярность xz′+zx′−2yy′ и паросочетание на абсолютных точках."""
    infinity = q * q
    for y, z in product(range(q), repeat=2):
        u = y * q + z
        for b in range(q):
            v = b * q + (2 * y * b - z) % q
            if u < v:
                yield u, v
        yield u, infinity + 2 * y % q
    for i in range(q):
        yield infinity + i, infinity + q
    conic = [i * q + i * i % q for i in range(q)] + [infinity + q]
    yield from zip(conic[::2], conic[1::2])


def _hoffman_singleton():
    """Пять пятиугольников, пять пентаграмм и рёбра между ними."""
    for i, j in product(range(5), repeat=2):
        yield 5 * i + j, 5 * i + (j + 1) % 5
        yield 25 + 5 * i + j, 25 + 5 * i + (j + 2) % 5
        for k in range(5):
            yield 5 * i + j, 25 + 5 * k + (j + i * k) % 5


def _incidence(q):
    """Инцидентность точек и прямых проективной плоскости над полем простого порядка."""
    infinity = q * q
    m = infinity + q + 1
    for x, y in product(range(q), repeat=2):
        point = x * q + y
        for slope in range(q):
            yield point, m + slope * q + (y - slope * x) % q
        yield point, m + infinity + x
    for slope in range(q + 1):
        for intercept in range(q):
            yield infinity + slope, m + slope * q + intercept
        yield infinity + slope, 2 * m - 1


def _shifts(n, m):
    """Даёт N сдвигов, покрывающих разностями группу порядка m, либо None."""
    # Линейка Вихмана с N отметками, максимальная длина при r ≈ (N−4)/6.
    r = (n - 1) // 6
    s = n - 4 * r - 3
    length = (4 * r + 3) * (r + s + 1) + r
    if m // 2 <= length:
        gaps = [1] * r + [r + 1] + [2 * r + 1] * r + [4 * r + 3] * s
        gaps += [2 * r + 2] * (r + 1) + [1] * r
        return tuple(accumulate(gaps, initial=0))
    if n > 12:
        return None

    # Положительные сертификаты за пределами гарантированной серии.
    # Ищем лишь покрытия с 0 и 1. Неудача ничего не исключает.
    left = 5000
    target = m // 2
    chosen = [0, 1]

    def visit(mask):
        nonlocal left
        left -= 1
        if not left:
            return None
        k = len(chosen)
        holes = target - mask.bit_count()
        if k == n:
            return tuple(chosen) if not holes else None
        if 2 * holes > (n - k) * (n + k - 1):
            return None
        for x in range(chosen[-1] + 1, m - (n - k) + 1):
            updated = mask
            for y in chosen:
                updated |= 1 << min(x - y, m - x + y)
            chosen.append(x)
            result = visit(updated)
            chosen.pop()
            if result or not left:
                return result
        return None

    return visit(1 << 1)


def support(n, w):
    """Возвращает рёбра графа слоёв при K=N−1 и L=1, либо None без конструкции.

    @param n Размер клики и степень графа слоёв.
    @param w Число слоёв, метки от 0 до W−1.
    @return Кортеж неориентированных рёбер с меньшим концом первым или None.
    """
    if n < 3 or w <= 2 * n:
        return None
    if (n, w) == (7, 50):
        return tuple((min(u, v), max(u, v)) for u, v in _hoffman_singleton())
    q = n - 1
    order = q * q + q + 1
    if w in (order, 2 * order) and all(q % i for i in range(2, isqrt(q) + 1)):
        if w == 2 * order:
            return tuple(_incidence(q))
        if q % 2:
            return tuple(_brown(q))
    if n >= 4 and w % 2 == 0 and n * n <= w <= 2 * order:
        m = w // 2
        if shifts := _shifts(n, m):
            return tuple((i, m + (i + t) % m) for i in range(m) for t in shifts)
    return None
