"""Достаточная раскраска для диаметра не больше четырёх, см. docs/layer_coloring.md."""

from itertools import combinations

from .codec import pairs, ring
from .verify import rebuild


def _partitions(n, m):
    """Распределяет дополнительные r вершин между q блоками по возможности поровну."""
    q, r = divmod(n, m)
    if r:
        groups = [[] for _ in range(m)]
        i = 0
        for block in range(q):
            for group in groups:
                group.append(i)
                i += 1
            for c in range(block, r, q):
                groups[c].append(i)
                i += 1
        yield groups
    order = list(range(n))
    # При большом основании проверяем только исходное разбиение.
    for shift in range(n if n <= 64 else 1):
        if shift:
            order[shift - 1], order[shift] = order[shift], order[shift - 1]
        groups = [order[c::m] for c in range(m)]
        if shift:
            order[shift - 1], order[shift] = order[shift], order[shift - 1]
        yield groups


def _groups(adj, m):
    """Проверяет цвета и допустимость исключения для единственного малого цвета."""
    n = len(adj)
    closed = [row | {i} for i, row in enumerate(adj)]
    for groups in _partitions(n, m):
        for c, group in enumerate(groups):
            reached = set().union(*(closed[x] for x in group))
            if len(reached) == n:
                continue
            # При единственном малом цвете его дефекты могут уйти в общий третий слой.
            if c == m - 1 and n % m == m - 1:
                missed = set(range(n)) - reached
                if any(missed.issubset(other) for other in groups[:-1]):
                    return groups
            break
        else:
            return groups
    return None


def construct(n, k, w, h):
    """Строит внешнее паросочетание для L=1 и проверенного основания диаметра ≤2.

    @param n Число вершин в основании.
    @param k Внутренняя степень.
    @param w Число слоёв.
    @param h Хорды фиксированного основания.
    @return Рёбра либо None, если пробные раскраски не подошли.
    """
    if w < 4 or w - 1 > n or (n * w) % 2:
        return None
    groups = _groups(rebuild(n, k, 1, 0, h), w - 1)
    if groups is None:
        return None
    return _join(n, w, groups)


def _join(n, w, groups):
    """Назначает большие группы первыми. Разные слои получают встречные группы равного размера."""
    # r-регулярный граф больших групп. При нечётном r добавляем антиподы.
    r = n % (w - 1)
    steps = set(range(1, r // 2 + 1))
    steps.update(w - i for i in range(1, r // 2 + 1))
    if r % 2:
        steps.add(w // 2)
    labels = []
    for a in range(w):
        # При равенстве ключа сохраняем порядок номеров слоёв. У противоположных
        # слоёв при r=W−2 все большие цвета обязаны указывать на одинаковые слои.
        neighbors = sorted((b for b in range(w) if a != b), key=lambda b: (b - a) % w not in steps)
        labels.append(dict(zip(neighbors, groups, strict=True)))
    return tuple(
        (a * n + x, b * n + y)
        for a, b in combinations(range(w), 2)
        for x, y in zip(labels[a][b], labels[b][a], strict=True)
    )


def _rook(n, m):
    """Удаляет d диагональных клеток и восстанавливает степень без потери доминирования строк."""
    d = m * m - n
    position = {}
    rows = [[] for _ in range(m)]
    cols = [[] for _ in range(m)]
    for i, row in enumerate(rows):
        # Вход в строку из предыдущей по столбцу i+1, выход в следующую по i+2.
        for t in (1, *range(3, m), 0, 2):
            if t == 0 and i < d:
                continue
            j = (i + t) % m
            v = position[i, j] = len(position)
            row.append(v)
            cols[j].append(v)
    edges = [edge for clique in rows + cols for edge in combinations(clique, 2)]
    for i in range(d):
        others = [j for j in range(m) if j != i]
        for j, t in zip(others, others[1:] + others[:1], strict=True):
            edges.append((position[i, j], position[t, i]))
    cycle = set(ring(n))
    h = tuple(edge for edge in pairs(edges) if edge not in cycle)
    return h, _join(n, m + 1, rows[d:] + rows[:d])


def candidate(n, k, w):
    """Возвращает оптимальное основание и внешние рёбра в серии Q=4 или None вне неё.

    @param n Число вершин в основании.
    @param k Внутренняя степень.
    @param w Число слоёв.
    """
    m = w - 1
    if (
        m < 4
        or k != 2 * m - 2
        or not 2 * m + 2 <= n <= m * m
        or n == 3 * m
        or (m == 4 and n == 16)
        or (n * w) % 2
    ):
        return None
    q, r = divmod(n, m)
    a = (m + (r + q - 1) // q) // 2
    b = m - 1 - a
    if n > (2 * a + 1) * (2 * b + 1):
        return _rook(n, m)
    steps = set(range(1, a + 1))
    for j in range(1, b + 1):
        if (j - 1) * (2 * a + 1) + a >= n // 2:
            break
        steps.add(min(j * (2 * a + 1), (n - 1) // 2))
    for d in range(a + 1, (n + 1) // 2):
        if len(steps) == m - 1:
            break
        steps.add(d)
    h = pairs((i, (i + d) % n) for d in steps - {1} for i in range(n))
    e = construct(n, k, w, h)
    if e is None:
        raise ValueError("Нарушена конструкция доминирующих цветов")
    return h, e
