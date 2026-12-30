"""Полный контроль на размеченных графах. Запуск из корня: python -m research.check_v13_small.

Перебор квот и вычисление диаметров не вызывают GRE. Для каждого набора
параметров подсчитываем все векторы диаметров вложенных графов, без отбора
по оптимальности основания или симметрии. Результат в JSON пишется в stdout.
"""

import json
from collections import Counter
from functools import lru_cache
from itertools import combinations, permutations

import networkx as nx
import numpy as np


def cases():
    for n in range(4, 10):
        for k in range(3, n):
            if n * k % 2 == 0:
                yield n, k
    for n in range(4, 7):
        for k in range(3, n):
            if n * k % 2 == 0:
                for l in range(1, n + 1):
                    yield n, k, 2, l
    for w in (3, 4):
        for l in (1, 4 * (w - 1) - 1, 4 * (w - 1)):
            yield 4, 3, w, l
    for l in (1, 8):
        yield 8, 3, 2, l
    for l in range(1, 5):
        for m in (1, 8):
            yield 4, 3, 2, l, 2, m
    yield 6, 3, 2, 1, 2, 12
    yield 8, 3, 2, 8, 2, 16
    yield 4, 3, 2, 1, 3, 16


def _regular(allowed, degree):
    """Фиксируем весь остаток строки вершины с наибольшей недостающей степенью."""
    n = len(allowed)
    rows, need = [0] * n, [degree] * n

    def choose():
        d = max(need)
        if not d:
            yield tuple(rows)
            return
        x = need.index(d)
        need[x] = 0
        # До выбора x все уже назначенные соседи x имеют нулевой остаток.
        for group in combinations((y for y in allowed[x] if need[y]), d):
            for y in group:
                need[y] -= 1
                rows[x] |= 1 << y
                rows[y] |= 1 << x
            yield from choose()
            for y in group:
                need[y] += 1
                rows[x] ^= 1 << y
                rows[y] ^= 1 << x
        need[x] = d

    yield from choose()


@lru_cache(maxsize=3)
def _parts(n, copies, degree):
    """Все варианты добавочных рёбер, включая несвязные на уровне копий."""
    size = n * copies
    if not 4 <= size <= 32:
        raise ValueError("Для контрольной серии нужны графы на 4–32 вершинах")
    if copies == 1:  # Хорды
        allowed = [[j for j in range(n) if 1 < abs(i - j) < n - 1] for i in range(n)]
    else:
        allowed = [[j for j in range(size) if i // n != j // n] for i in range(size)]
    available = len(allowed[0])
    q = min(degree, available - degree)
    if copies == 2 and q == 1:
        # Каждый допустимый граф двудольной степени один — ровно одна перестановка.
        images = np.array(list(permutations(range(n))), dtype=np.uint32)
        parts = np.column_stack((1 << (n + images), 1 << images.argsort(axis=1))).astype(np.uint32)
    else:
        parts = np.fromiter(_regular(allowed, q), dtype=(np.uint32, size))
    if q != degree:
        parts ^= np.array([sum(1 << v for v in row) for row in allowed], dtype=np.uint32)
    return parts


def _append(base, copies, degree):
    n = len(base)
    size = n * copies
    parts = _parts(n, copies, degree)
    shifts = np.arange(size, dtype=np.uint32)
    inside = np.kron(np.eye(copies, dtype=np.uint8), base)
    for start in range(0, len(parts), 4096):
        rows = parts[start : start + 4096]
        links = ((rows[:, :, None] >> shifts) & 1).astype(np.uint8)
        yield links | inside


def _diameters(graphs):
    """Первая положительная степень I+A без нулей. Для несвязных графов ответ 0."""
    n = graphs.shape[1]
    result = np.zeros(len(graphs), dtype=np.int16)
    step = graphs | np.eye(n, dtype=np.uint8)
    power = step
    for radius in range(1, n):
        done = power.all(axis=(1, 2))
        result[done & (result == 0)] = radius
        if done.all():
            break
        # После каждого умножения оставляем только признак положительности.
        # Каждый элемент произведения ≤ n ≤ 32, так что uint8 достаточен.
        following = np.minimum(power @ step, 1)
        if np.array_equal(power, following):
            break
        power = following
    return result


def _chains(params):
    if len(params) == 2:
        n, k = params
        rim = np.eye(n, k=1, dtype=np.uint8)
        rim[0, n - 1] = 1
        for group in _append(rim | rim.T, 1, k - 2):
            yield (), group
        return
    for prefix, bases in _chains(params[:-2]):
        for d, base in zip(_diameters(bases), bases, strict=True):
            if d:  # Цилиндр обязан быть связен даже при полной межцилиндровой квоте.
                for group in _append(base, *params[-2:]):
                    yield (*prefix, int(d)), group


def counts(params):
    """Числа цепочек с каждым возможным вектором диаметров."""
    hist = Counter()
    for prefix, graphs in _chains(params):
        for d, count in enumerate(np.bincount(_diameters(graphs))):
            if d and count:
                hist[(*prefix, d)] += int(count)
    if not hist:
        raise AssertionError(("Нет допустимых графов", params))
    return hist


def _measure(params, edges):
    """Проверка всех размеченных копий и диаметров через списки смежности NetworkX."""
    n, k, w, l, c, m = params + (1, 0) * (3 - len(params) // 2)
    order = n * w * c
    graph = nx.Graph(edges)
    if set(graph) != set(range(order)) or nx.number_of_selfloops(graph) or graph.size() != len(edges):
        raise AssertionError(("Нарушена простота или нумерация", params))
    if any(not graph.has_edge(i, (i + 1) % n) for i in range(n)):
        raise AssertionError(("Нет цикла", params))
    values = []
    for width, degree in ((n, k), (n * w, k + l), (order, k + l + m))[: len(params) // 2]:
        base = graph.subgraph(range(width))
        if any(d != degree for _, d in base.degree):
            raise AssertionError(("Нарушена квота", params, width))
        for start in range(width, order, width):
            copy = graph.subgraph(range(start, start + width))
            if copy.size() != base.size() or any(
                not copy.has_edge(start + u, start + v) for u, v in base.edges
            ):
                raise AssertionError(("Нарушено равенство копий", params, width, start))
        values.append(nx.diameter(base))
    return tuple(values)


def verify(params):
    hist = counts(params)
    free = tuple(map(min, zip(*hist, strict=True)))
    sequential = min(hist)
    # Каждый связный префикс допускает продолжение при заданных квотах.
    # Поэтому покоординатные минимумы здесь относятся ко всем основаниям.
    from engine.free_minimum import bounds, minimize
    from engine.free_model import Spec
    from engine.free_witness import _python_diameter, check_graph

    for level, optimum in enumerate(free, start=1):
        key = params[: 2 * level]
        p = Spec(*key)
        for limit in bounds(p):
            if (limit.lo is not None and limit.lo > optimum) or (
                limit.hi is not None and limit.hi < optimum
            ):
                raise AssertionError(("Неверная оценка", key, limit, optimum))
        result = minimize(p, edges=True, seconds=10)
        if not result["proved"] or any(
            result[k] != optimum for k in ("minimum", "lb", "ub", "witness_diameter")
        ):
            raise AssertionError(("Расхождение минимума", key, optimum, result))
        edges = result["edges"]
        vector = _measure(key, edges)
        if vector[-1] != optimum or not any(v[:level] == vector for v in hist):
            raise AssertionError(("Недопустимый вектор диаметров", key, vector))
        if check_graph(p, edges) != optimum or _python_diameter(p, edges) != optimum:
            raise AssertionError(("Расхождение в проверках графа", key))
    return {
        "params": params,
        "graphs": sum(hist.values()),
        "diameters": [dict(vector=v, count=q) for v, q in sorted(hist.items())],
        "free": free,
        "sequential": sequential,
        "simultaneous": hist[free],
    }


if __name__ == "__main__":
    print(json.dumps([verify(p) for p in cases()], ensure_ascii=False, indent=2))
