"""Диаметр два при W=3, L=2 и 2K≥N. Построение через дополнение, см. docs/three_layers.md."""

from itertools import combinations

from .three_layers import _stars


def _missing(n, d):
    """Строит d-регулярное дополнение с запретом пар образов вне пар инволюции."""
    m = n // 2
    adj = [bytearray(n) for _ in range(n)]

    def edge(u, v):
        adj[u][v] = adj[v][u] = 1

    def star(u, j):
        edge(u, 2 * j)
        edge(u, 2 * j + 1)

    blocks, remainder = divmod(d, 4)
    special = d == m - 1 and m % 4 == 0
    lengths = iter(s for s in range(1, (m + 1) // 2) if not special or s != m // 4)
    for _ in range(blocks):
        s, t = next(lengths), next(lengths)
        for i in range(m):
            star(2 * i, (i + s) % m)
            star(2 * i + 1, (i + t) % m)
    if special:
        # Прошлые блоки не использовали расстояния M/4 и M/2.
        for start in range(m // 4):
            for u, j in _stars(4, 4):
                star(2 * (start + (u // 2) * (m // 4)) + u % 2, start + j * (m // 4))
        return adj
    if remainder:
        for i in range(m):
            edge(2 * i, 2 * i + 1)
    if remainder == 2:
        s = next(lengths)
        for i in range(m):
            edge(2 * i + 1, 2 * ((i + s) % m))
    if remainder == 3:
        for sign in (0, 1):
            s = next(lengths)
            for i in range(m):
                edge(2 * i + sign, 2 * ((i + s) % m) + sign)
    if n % 2:
        # В нечётном порядке d чётно. При d=2 первый шаг идёт от минуса,
        # при d≥4 от плюса. Каждый конец выбирается из новой пары.
        for i in range(0, d, 2):
            u, v = 2 * i + int(d == 2), 2 * (i + 1)
            adj[u][v] = adj[v][u] = 0
            edge(u, n - 1)
            edge(v, n - 1)
    return adj


def _cycle(missing):
    """Убирает отсутствующие рёбра из циклического порядка переворотами отрезков."""
    n = len(missing)
    order = list(range(n))
    while True:
        for i, v in enumerate(order):
            if missing[order[i - 1]][v]:
                break
        else:
            return order
        # Разрыв теперь между последней и первой вершинами.
        order = order[i:] + order[:i]
        a, b = missing[order[-1]], missing[order[0]]
        for j in range(1, n - 2):
            if not a[order[j]] and not b[order[j + 1]]:
                order[: j + 1] = reversed(order[: j + 1])
                break
        else:
            raise ValueError("Нарушена оценка степени для гамильтонова цикла")


def candidate(n, k):
    """Возвращает хорды оптимального основания и межслойные рёбра либо None вне серии.

    @param n Число вершин в основании.
    @param k Внутренняя степень.
    """
    if n < 4 or k < 3 or k >= n or n * k % 2 or 2 * k < n:
        return None
    missing = _missing(n, n - 1 - k)
    order = _cycle(missing)
    position = [0] * n
    for i, u in enumerate(order):
        position[u] = i
    h = tuple(
        (i, j)
        for i, u in enumerate(order)
        for j in range(i + 2, n - int(i == 0))
        if not missing[u][order[j]]
    )
    perm = [position[u ^ 1] if u < n - n % 2 else position[u] for u in order]
    e = tuple((a * n + i, b * n + perm[i]) for a, b in combinations(range(3), 2) for i in range(n))
    return h, e
