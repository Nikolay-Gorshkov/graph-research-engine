"""Явные старты при L=1. См. docs/layer_blocks.md."""

from functools import lru_cache
from itertools import combinations, islice, permutations, product

from . import layer_far, layer_geometry
from .verify import rebuild


def _ports(n, w, links, order=None):
    """Назначает каждому концу ребра мультиграфа слоёв свободную вершину.

    @param n Число вершин в слое.
    @param w Число слоёв.
    @param links Последовательность пар слоёв с повторами.
    @param order Локальный порядок вершин, общий для всех слоёв.
    """
    free = [iter(range(n) if order is None else order) for _ in range(w)]
    return tuple((a * n + next(free[a]), b * n + next(free[b])) for a, b in links)


def _fill(w, count):
    """Строит мультиграф степени count при чётном произведении числа слоёв на степень."""
    if w % 2:
        for _ in range(count // 2):
            for a in range(w):
                yield a, (a + 1) % w
    else:
        for _ in range(count):
            for a in range(0, w, 2):
                yield a, a + 1


def _four(n, w):
    """Строит N-регулярный мультиграф со сравнимыми окрестностями несмежных вершин."""
    b = w // 2
    links = list(product(range(b), range(b, w)))
    if w % 2:
        h, r = n - b, n // 2
        p = (r + h - 1) // h
        # В большей части нужен избыток в r рёбер. При p²>r разницу
        # компенсируем кратным ребром меньшей части.
        links.extend(product(range(b, b + p), range(b + p, b + 2 * p)))
        for i in range(r - p * p):
            links.append((b + i % p, b + p + i % p))
        links.extend([(0, 1)] * max(0, p * p - r))
    free = [n] * w
    for a, c in links:
        free[a] -= 1
        free[c] -= 1
    left = (i for i in range(b) for _ in range(free[i]))
    right = (i for i in range(b, w) for _ in range(free[i]))
    links.extend(zip(left, right, strict=True))
    return _ports(n, w, links)


def _five(n, w):
    """Ищет циркулянт диаметра два на слоях. Неудача не исключает диаметр пять."""
    m = n // 2
    a = m // 2
    jump = 2 * a + 1
    b = (w // 2 + a) // jump
    if b <= m - a:
        steps = [*range(1, a + 1), *(j * jump for j in range(1, b + 1))]
        steps += [1] * (m - len(steps))
    else:
        if w > 2 * m * (m + 1) + 1 + (n % 2) * (2 * m + 1):
            return None
        # Абелева граница иногда достижима за пределами гарантированной серии.
        for steps in islice(combinations(range(1, (w + 1) // 2), m), 2000):
            moves = {0, *steps, *(-s for s in steps)}
            if n % 2:
                moves.add(w // 2)
            if len({(i + j) % w for i in moves for j in moves}) == w:
                break
        else:
            return None
    links = [(i, (i + s) % w) for s in steps for i in range(w)]
    if n % 2:
        links.extend((i, i + w // 2) for i in range(w // 2))
    return _ports(n, w, links)


def _chords(order, adjacent):
    """Нумерует граф в порядке заданного гамильтонова цикла и выделяет хорды."""
    return tuple(
        (i, j)
        for i, j in combinations(range(len(order)), 2)
        if j - i not in (1, len(order) - 1) and adjacent(order[i], order[j])
    )


def _regular_pair(i, j, m, degree):
    """Проверяет ребро циркулянта заданной степени на m точках при i<j."""
    return min(j - i, m - j + i) <= degree // 2 or (degree % 2 and 2 * (j - i) == m)


def _balanced(m, s, k):
    """Строит дополнение с не более чем ⌊(s−1)/2⌋ пропусками в другом столбце.

    @param m Число столбцов, равное W−1.
    @param s Длина столбца, не менее трёх.
    @param k Степень искомого основания.
    """
    n = m * s
    d = n - 1 - k
    inside = min(s - 1, d)
    if s * inside % 2 or m * (d - inside) % 2:
        inside -= 1
    full, extra = divmod(d - inside, m - 1)

    def adjacent(x, y):
        """Сохраняет переходы по строкам и с конца строки на начало следующей."""
        i, a = x
        j, b = y
        if i == j:
            return not _regular_pair(a, b, s, inside)
        if i > j:
            i, j, a, b = j, i, b, a
        missing = full + _regular_pair(i, j, m, extra)
        return not 1 <= (b - a) % s <= missing

    h = _chords([(i, j) for j in range(s) for i in range(m)], adjacent)
    e = tuple(
        (a * n + b - 1 + j * m, b * n + a + j * m)
        for a, b in combinations(range(m + 1), 2)
        for j in range(s)
    )
    return h, e


def _exceptional():
    """Строит решение на 5 слоях по трём разрезам множества из четырёх элементов."""
    order = [0, 5, 2, 7, 9, 3, 4, 1, 10, 15, 8, 13, 6, 12, 11, 14]

    def value(x, mask):
        """Значение линейной формы над полем из двух элементов."""
        return (x & mask).bit_count() % 2

    h = _chords(order, lambda x, y: x // 4 != y // 4 and value(x ^ y, x // 4 ^ y // 4))
    edges = []
    for a, b in combinations(range(5), 2):
        forms = [((b - 1) ^ (c - int(c > a)), a ^ (c - int(c > b))) for c in range(5) if c not in (a, b)]
        pi = next(
            p
            for p in permutations(range(4))
            if all(value(x, u) == value(p[x], v) for u, v in forms for x in range(4))
        )
        for x in range(4):
            edges.append((16 * a + order.index(4 * (b - 1) + x), 16 * b + order.index(4 * a + pi[x])))
    return h, tuple(edges)


@lru_cache(maxsize=32)
def candidate(n, k, w):
    """Возвращает пару (хорды, переходы) для Q либо None вне конструктивных серий."""
    if w < 4:
        return None
    if (n, k, w) == (16, 6, 5):
        return _exceptional()
    if n == 2 * w - 1 and k == n - 3 and not w % 2:
        from . import layer_odd

        return layer_odd.candidate(w)
    s, rest = divmod(n, w - 1)
    if not rest and s >= 3 and (s // 2 + 1) * (w - 2) <= k < n - 2:
        return _balanced(w - 1, s, k)
    return None


def construct(n, k, w, h):
    """Возвращает внешние рёбра для фиксированного H или None для общего поиска.

    @param n Число вершин основания.
    @param k Внутренняя степень.
    @param w Число слоёв.
    @param h Хорды фиксированного основания.
    """
    if w < 4:
        return None
    if k == n - 1 and w > n + 1:
        if w <= 2 * n and (not w % 2 or 2 * (n - w // 2) ** 2 >= n):
            return _four(n, w)
        links = layer_geometry.support(n, w) or layer_far.support(n, w)
        if links:
            return _ports(n, w, links)
        return _five(n, w)
    d = n - 1 - k
    size = 2 if d == 1 else 2 * d + 1
    if n >= size * (w - 1):
        order = None
        if d == 1:
            adj = rebuild(n, k, 1, 0, h)
            order = [x for i, j in combinations(range(n), 2) if j not in adj[i] for x in (i, j)]
        links = [pair for pair in combinations(range(w), 2) for _ in range(size)]
        links.extend(_fill(w, n - size * (w - 1)))
        return _ports(n, w, links, order)
    return None
