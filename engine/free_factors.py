"""Исключение диаметра два для свободного цилиндра (12, 3, 2, 2).

В своём слое из вершины достижимы за два шага не более 1+3+6=10
вершин по внутренним рёбрам и ещё две через внешний слой. Поэтому
каждый внутренний шар обязан иметь размер 10. Граф F пар на расстоянии
больше двух в колесе тогда 2-регулярен. Два внешних ребра каждой вершины
обязаны давать через своих партнёров ровно двух разных соседей по F.

Внешние рёбра образуют чередующиеся циклы. Проход через одну вершину
такого цикла даёт в каждом слое цикл F в том же порядке. Внешний цикл
длины четыре невозможен, иначе обе двухшаговые цели совпадают. Поэтому
циклы F двух слоёв сопоставляются по длине, с выбором начала и направления.

Ниже проверены все колёса без ограничения на их диаметр. В каждом
оставшемся случае имеется цикл F уникальной длины t, на котором внутренние
соседи задаются одинаковыми шагами S в каждой позиции. Для t=3 шагов
нет, для t=8 это ±3. Из позиции i во втором слое доступны две позиции
a±i и a±i+1, где знак фиксирован. Чтобы за два шага попасть в тот же
цикл второго слоя, внутренний шаг должен остаться на выбранном цикле:
внешнее ребро соединяет только соответствующие циклы. Шаг до перехода
или после него даёт те же смещения S, так как S=-S. Итого доступны
не более 2(1+|S|) позиций, а это строго меньше t в обоих случаях.
"""

from collections import Counter
from functools import cache
from math import comb, prod

from .free_model import Spec


def _total():
    """Подсчёт всех колёс по включениям и исключениям.

    У j непересекающихся рёбер пути на n вершинах есть C(n−j,j)
    размещений, поскольку после сжатия каждого ребра выбираем j позиций.
    Для цикла различаем случаи без замыкающего ребра и с ним. Остальные
    12−2j вершин можно разбить на пары (11−2j)!! способами.
    """
    total = 0
    for j in range(7):
        placements = comb(12 - j, j) + (comb(11 - j, j - 1) if j else 0)
        total += (-1) ** j * placements * prod(range(1, 12 - 2 * j, 2))
    return total


def _long_cycles():
    """Оставляет ровно колёса без треугольников и четырёхциклов.

    Если в коротком цикле одна хорда, её длина вдоль обода 2 или 3.
    Если их две, они чередуются с двумя рёбрами обода. Достаточно
    при добавлении хорды сверить соседей обоих концов с уже выбранными
    парами. Отброшенная ветвь не допускает внутреннего шара размера 10.
    """
    rim = [{(i - 1) % 12, (i + 1) % 12} for i in range(12)]
    partner = [-1] * 12

    def extend(left):
        if not left:
            yield tuple(partner)
            return
        i = left[0]
        a, b = rim[i]
        for j, v in enumerate(left[1:], 1):
            if 4 <= v - i <= 8 and partner[a] not in rim[v] and partner[b] not in rim[v]:
                partner[i], partner[v] = v, i
                yield from extend(left[1:j] + left[j + 1 :])
                partner[i] = partner[v] = -1

    yield from extend(tuple(range(12)))


def _rotations(partner):
    """Поворот одновременно переносит номер вершины и номер её партнёра."""
    return {tuple((partner[(v - shift) % 12] + shift) % 12 for v in range(12)) for shift in range(12)}


def _profiles():
    counts = Counter({(): _total()})
    # Расстояния, порядок циклов F и шаги S при переименовании сохраняются.
    # Мощность орбиты считаем явно на случай нетривиального стабилизатора.
    seen = set()
    for partner in _long_cycles():
        if partner in seen:
            continue
        orbit = _rotations(partner)
        seen.update(orbit)
        counts[()] -= len(orbit)
        adj = [{(i - 1) % 12, (i + 1) % 12, j} for i, j in enumerate(partner)]
        left = set(range(12))
        far = []
        for i, row in enumerate(adj):
            missing = left - {i} - row - set().union(*(adj[u] for u in row))
            if len(missing) != 2:
                return None
            far.append(missing)
        cycles = []
        while left:
            cycle = [left.pop()]
            while choices := far[cycle[-1]] & left:
                v = min(choices)
                left.remove(v)
                cycle.append(v)
            cycles.append(cycle)
        lengths = tuple(sorted(map(len, cycles)))
        if lengths == (4, 8):
            big = max(cycles, key=len)
            if any(adj[v].intersection(big) != {big[i - 3], big[(i + 3) % 8]} for i, v in enumerate(big)):
                return None
        elif lengths.count(3) != 1:
            # Для непредвиденного профиля требуется новое обоснование.
            return None
        # В треугольнике F каждая пара по определению отсутствует в колесе.
        counts[lengths] += len(orbit)
    return counts


@cache
def _verified() -> bool:
    return _profiles() == {(): 3302, (3, 9): 12, (4, 8): 12}


def excluded(p: Spec) -> bool:
    """Возвращает True, только если описанное препятствие исключает диаметр два."""
    return p == Spec(12, 3, 2, 2) and _verified()
