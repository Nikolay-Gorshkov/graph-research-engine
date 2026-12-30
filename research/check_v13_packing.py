"""Проверка всех строк таблицы §3.5. Запуск из корня: python -m research.check_v13_packing.

Каждый граф строит GRE. Измерение по рёбрам независимо от вычисления
границ, нумерации классов, формулы центров и штатного проверяющего кода.
Для последней строки требуется память под список из 16 775 100 рёбер.
"""

import json
from itertools import combinations

from engine.cylinder_packing import packing_edges
from engine.free_model import Spec


def verify(n: int, w: int, d: int) -> dict:
    l = w - 1 - d
    p = Spec(n, n - 1, w, l)
    edges = packing_edges(p)
    size = n * w
    expected = size * (n - 1 + l) // 2
    if edges is None or len(edges) != expected:
        raise ValueError(f"{p}: неверное число рёбер")

    # Проверим полноту каждой копии и точное число разных внешних соседей.
    inside = [0] * size
    links = [set() for _ in range(size)]
    bits = [1 << i for i in range(n)]
    for x, y in edges:
        if not (0 <= x < y < size):
            raise ValueError(f"{p}: недопустимое ребро {(x, y)}")
        if x // n == y // n:
            inside[x] |= bits[y % n]
            inside[y] |= bits[x % n]
        else:
            links[x].add(y)
            links[y].add(x)
    del edges
    if any(row.bit_count() != n - 1 for row in inside) or any(len(row) != l for row in links):
        raise ValueError(f"{p}: нарушена квота или повторено ребро")

    # При наличии соседа в нужном слое достаточно одного внутреннего шага.
    # Для остальных пар вычисляем пересечение списков внешних соседей.
    missing = [[[] for _ in range(w)] for _ in range(w)]
    for x, row in enumerate(links):
        i = x // n
        reached = {y // n for y in row}
        for j in range(w):
            if j != i and j not in reached:
                missing[i][j].append(x)
    count = 0
    for i, j in combinations(range(w), 2):
        for x in missing[i][j]:
            for y in missing[j][i]:
                if links[x].isdisjoint(links[y]):
                    raise ValueError(f"{p}: расстояние между {x} и {y} больше двух")
                count += 1
    # Ввиду d>0 и точной внешней степени у каждой вершины есть несосед.
    return dict(
        n=n, k=n - 1, w=w, l=l, deficit=d, vertices=size, edges=expected, via_third=count, diameter=2
    )


if __name__ == "__main__":
    rows = [(160, 27, 1), (84, 42, 2), (260, 63, 3), (570, 90, 4)]
    print(json.dumps([verify(*case) for case in rows], indent=2))
