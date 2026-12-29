"""Явные свидетели §4.3 НИР v12 для двух цилиндров из трёх полных слоёв."""

from itertools import combinations, islice
from math import isqrt

from .free_model import Spec


def _matchings(n: int, a: int, b: int, table_first: bool):
    """Разбить все пары между копиями на 6n совершенных паросочетаний.

    Каждое задаётся шестью тройками (начало группы X, начало группы Y,
    сдвиг по модулю n). Группа X_ik состоит из вершин слоя i, имеющих
    партнёра в слое k. Группы и нумерация во второй копии такие же.
    """
    group = {(i, k): 2 * n * i + n * ((k - i) % 3 - 1) for i in range(3) for k in range(3) if i != k}
    rows = [(group[(k + 1) % 3, k], group[(k + 2) % 3, k]) for k in range(3)]

    def diagonal(r):
        return [(u, v, s) for x, y in rows for u, v, s in ((x, x, r), (y, y, r + b))]

    def opposite(r):
        return [(u, v, s) for x, y in rows for u, v, s in ((x, y, r + b - 1), (y, x, r))]

    # Таблица сдвигов §4.3. Каждая пара групп с одинаковым вторым
    # индексом k получает по b диагональных или a встречных сдвигов.
    if table_first:
        for r in range(b):
            yield diagonal(r)
        for j in range(a):
            yield opposite(-b * j)

    # Сначала X_ik → Y_ki. Это и свидетель при M=1, и добавочное
    # паросочетание после таблицы при M=q+1. Остальные три перестановки
    # вместе с ним обходят все группы Y с вторым индексом, отличным от k.
    for pattern in range(4):
        destinations = []
        for (i, k), u in group.items():
            h = 3 - i - k
            dest = ((k, i), (h, i), (k, h), (i, h))[pattern]
            destinations.append((u, group[dest]))
        for r in range(n):
            yield [(u, v, r) for u, v in destinations]

    # Добираем оставшиеся сдвиги тех же клеток без повторов.
    for r in range(b if table_first else 0, n):
        yield diagonal(r)
    used = {(-b * j) % n for j in range(a)} if table_first else set()
    for r in range(n):
        if r not in used:
            yield opposite(r)


def three_edges(p: Spec) -> list[tuple[int, int]] | None:
    """Все рёбра при K=N−1, W=3, L=1, C=2 для любой допустимой квоты M.

    Для q=⌈√N⌉ и N>12 таблица даёт диаметр ≤3 при M=q и 2 при M>q.
    Для N≤12 используем a=1 из следствия к §4.3. При M<q достаточно
    первого паросочетания X_ik → Y_ki, дающего диаметр ≤3. Здесь
    строится свидетель, нижняя граница устанавливается отдельно.
    """
    if (p.k, p.w, p.l, p.c) != (p.n - 1, 3, 1, 2):
        return None

    n = p.n // 2  # 3N чётно по условию L=1.
    span = 3 * p.n
    edges = []
    for base in range(0, p.size, p.n):
        edges.extend(combinations(range(base, base + p.n), 2))
    # В каждом слое первая половина соединена со следующим слоем,
    # вторая с предыдущим. Номера внутри соответствующих групп совпадают.
    for copy in (0, span):
        for i in range(3):
            u = copy + i * p.n
            v = copy + (i + 1) % 3 * p.n + n
            edges.extend((min(u, v) + r, max(u, v) + r) for r in range(n))

    q = isqrt(p.n - 1) + 1
    a = 1 if p.n <= 12 else q // 2
    for matching in islice(_matchings(n, a, q - a, p.m >= q), p.m):
        for u, v, shift in matching:
            edges.extend((u + r, span + v + (r + shift) % n) for r in range(n))
    return edges
