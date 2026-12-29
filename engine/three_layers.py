"""Явная конструкция для W=3, L=2, N=2K+2. Доказательство в docs/three_layers.md."""

from itertools import combinations

from .codec import pairs


def _stars(m, first):
    """Выдаёт для каждой пары групп номер центра и номер группы с двумя листьями."""
    if first == 5:
        for i in range(5):
            yield 2 * i, (i + 1) % 5
            yield 2 * i + 1, (i + 2) % 5
    for z in range(5 if first == 5 else 0, m, 4):
        for i in range(3):
            yield 2 * (z + i), z + (i + 1) % 3
            yield 2 * (z + i) + 1, z + 3
        for i in range(z):
            for j in range(4):
                yield 2 * i + j // 2, z + j


def _tournament(m):
    """Строит основание диаметра два и инволюцию в нумерации по гамильтонову циклу."""
    cycle = [0, 2, 4, 1, 6, 5, 7, 3] if m % 4 == 0 else [0, 2, 4, 1, 5, 8, 6, 9, 3, 7]
    first = len(cycle) // 2
    for z in range(first, m, 4):
        # Оба конца первого ребра чётные. После вставки это свойство сохранится.
        cycle[1:1] = [2 * z + v for v in (0, 3, 7, 5, 6, 1, 4, 2)]
    position = [0] * len(cycle)
    for i, v in enumerate(cycle):
        position[v] = i
    h = pairs(
        (position[u], position[v])
        for u, j in _stars(m, first)
        for v in (2 * j, 2 * j + 1)
        if abs(position[u] - position[v]) not in (1, 2 * m - 1)
    )
    return h, [position[v ^ 1] for v in cycle]


def _circulant(n, k):
    """Даёт основание диаметра два для случая, в котором диаметр цилиндра равен трём."""
    m = k // 2
    steps = set(range(2, m + 1)) if k % 2 else {*range(2, m), m + 2}
    h = [(i, (i + step) % n) for step in steps for i in range(n)]
    if k % 2:
        h.extend((i, i + n // 2) for i in range(n // 2))
    return pairs(h)


def candidate(n, k):
    """Строит решение для трёх слоёв с двумя внешними соседями.

    @param n Число вершин в основании.
    @param k Внутренняя степень.
    @return Хорды и внешние рёбра либо None вне серии.
    """
    if k < 3 or n != 2 * k + 2:
        return None
    if k % 4 in (0, 3):
        h, perm = _tournament(k + 1)
    else:
        h, perm = _circulant(n, k), range(n)
    e = tuple((a * n + i, b * n + perm[i]) for a, b in combinations(range(3), 2) for i in range(n))
    return h, e
