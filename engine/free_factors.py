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

from .free_model import Spec


def _matchings(left: tuple[int, ...]):
    """Паросочетания из хорд. Каждая ветвь фиксирует партнёра наименьшей вершины."""
    if not left:
        yield ()
        return
    u = left[0]
    for i, v in enumerate(left[1:], 1):
        if 1 < v - u < 11:
            for tail in _matchings(left[1:i] + left[i + 1 :]):
                yield ((u, v),) + tail


def _profiles():
    counts = Counter()
    for chords in _matchings(tuple(range(12))):
        adj = [{(i - 1) % 12, (i + 1) % 12} for i in range(12)]
        for u, v in chords:
            adj[u].add(v)
            adj[v].add(u)
        left = set(range(12))
        far = []
        for i, row in enumerate(adj):
            missing = left - {i} - row - set().union(*(adj[u] for u in row))
            if len(missing) != 2:
                break
            far.append(missing)
        if len(far) != 12:
            counts[()] += 1
            continue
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
        # В треугольнике F каждая пара по определению отсутствует в колесе.
        counts[lengths] += 1
    return counts


@cache
def _verified() -> bool:
    return _profiles() == {(): 3302, (3, 9): 12, (4, 8): 12}


def excluded(p: Spec) -> bool:
    """Возвращает True, только если описанное препятствие исключает диаметр два."""
    return p == Spec(12, 3, 2, 2) and _verified()
