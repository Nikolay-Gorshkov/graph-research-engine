"""Явные межслойные рёбра из конечных упаковок приложения Б."""

from itertools import combinations
from math import gcd

from .free_model import Spec


def packing_shape(n: int, w: int, d: int) -> tuple[int, int, int] | None:
    """Конечная конструкция приложения Б, в том числе все строки таблицы §3.5.

    Для t=2 берём все сдвиги пар с разностями 1,...,⌊(r−1)/2⌋.
    Для t≥3 берём одну орбиту набора 0,1,3,...,2^(t−1)−1. Положительные
    разности 2^i(2^j−1) различны, при r≥2^t−1 они не пересекаются
    с отрицательными по модулю r и r+1. Для t=5 достаточно r≥25
    по набору 0,1,3,7,12. Так получаем ровно rho блоков через слой.

    Проверяем равенство N=rho·κ·g и все условия размещения центров,
    включая вместимость самого большого класса. Никаких предположений
    о достижимости всех меньших N или о величине O_d(L²) не делаем.
    """
    r, t = w // 3, d + 1
    if d < 1 or r < 4 * t:
        return None
    if t == 2:
        rho = 2 * ((r - 1) // 2)
    else:
        if not (t == 5 and r >= 25) and t >= (r + 1).bit_length():
            return None
        rho = t
    g = r // t
    kappa, rem = divmod(n, rho * g)
    if rem or not 2 * t <= kappa <= r - 2 * t:
        return None
    largest = (w + 2) // 3
    if largest * (kappa - t) <= kappa * g * t and all(gcd(i, kappa) == 1 for i in range(2, t + 1)):
        return rho, kappa, g
    return None


def _blocks(layers: range, rho: int, t: int, part: int):
    """Начала выделенных частей в слоях каждого блока, в порядке его меток."""
    if t == 2:
        seeds = [(0, j) for j in range(1, rho // 2 + 1)]
    elif t == 5:
        seeds = [(0, 1, 3, 7, 12)]
    else:
        seeds = [tuple((1 << j) - 1 for j in range(t))]
    used = [0] * len(layers)
    for seed in seeds:
        for i in range(len(layers)):
            block = []
            for j in seed:
                layer = (i + j) % len(layers)
                block.append(layers[layer] * rho * part + used[layer] * part)
                used[layer] += 1
            yield block


def _within(layers, blocks, n, part):
    """У пары слоёв не более одной отложенной части с каждой стороны."""
    omit = {}
    for block in blocks:
        for x, y in combinations(block, 2):
            a, b = min(x, y), max(x, y)
            omit[a // n, b // n] = (a % n, b % n)
    for i, j in combinations(layers, 2):
        a, b = omit.get((i, j), (n, n))
        for x in range(n if a == n else n - part):
            yield i * n + x + (x >= a) * part, j * n + x + (x >= b) * part


def _parameters(slot, kappa, t):
    """Пары (a,b), центры которых лежат в данном слое предыдущего класса."""
    cut = kappa - t
    if slot < kappa:
        for b in range(cut):
            yield slot, b
    elif slot < kappa + 2 * t:
        j, half = divmod(slot - kappa, 2)
        for a in range(cut, kappa) if half else range(cut):
            yield a, cut + j


def _centers(previous, layers, blocks, n, kappa, g, t):
    """Достраиваем контакты слоя предыдущего класса по одному на каждую цель."""
    offset = layers.start * n
    for slot, layer in enumerate(previous):
        used = bytearray(len(layers) * n)
        count = 0
        for a, b in _parameters(slot, kappa, t):
            for block in blocks:
                center = layer * n + count
                count += 1
                for i, start in enumerate(block, 1):
                    first = start + (b + a * i) % kappa * g
                    for y in range(first, first + g):
                        used[y - offset] = 1
                        yield min(center, y), max(center, y)
        available = (offset + i for i, mark in enumerate(used) if not mark)
        for x in range(n):
            center = layer * n + x
            for _ in range(len(layers) - (t * g if x < count else 0)):
                y = next(available)
                yield min(center, y), max(center, y)


def packing_edges(p: Spec) -> list[tuple[int, int]] | None:
    """Все рёбра конечной упаковки. В режиме одних границ достаточно packing_shape."""
    if p.stage != 2 or p.k != p.n - 1:
        return None
    n, w, t = p.n, p.w, p.w - p.l
    shape = packing_shape(n, w, t - 1)
    if shape is None:
        return None
    rho, kappa, g = shape
    classes = [range(i * w // 3, (i + 1) * w // 3) for i in range(3)]
    edges = [edge for j in range(w) for edge in combinations(range(j * n, (j + 1) * n), 2)]
    for j, layers in enumerate(classes):
        blocks = list(_blocks(layers, rho, t, kappa * g))
        edges.extend(_within(layers, blocks, n, kappa * g))
        edges.extend(_centers(classes[j - 1], layers, blocks, n, kappa, g, t))
    return edges
