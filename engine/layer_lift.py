"""Подъём двукратной системы троек на заданное колесо. См. docs/critical_layers.md."""

from collections import defaultdict
from itertools import combinations, permutations

from . import layer_design
from .verify import rebuild


def _dominating_pairs(cycles):
    """Разбивает вершины на пары без общего соседа в дополнении.

    @param cycles Циклы дополнения основания чётного порядка.
    @return Список из N/2 доминирующих пар.
    """
    pairs = []
    pending = ()
    for cycle in cycles:
        if len(cycle) % 2:
            # Включая треугольники. Число нечётных циклов чётно.
            if pending:
                pairs.extend(zip(pending, cycle[:3], strict=True))
                pending = ()
            else:
                pending = cycle[:3]
            cycle = cycle[3:]
        # У соседних вершин цикла длины хотя бы четыре нет общего соседа.
        pairs.extend(zip(cycle[::2], cycle[1::2], strict=True))
    return pairs


def _numbering(row, cycles):
    """Совмещает развёрнутую окрестность слоя с циклами дополнения колеса.

    @param row Для каждого другого слоя b словарь из номера вхождения тройки в третий слой c.
    @param cycles Циклы дополнения в исходной локальной нумерации.
    @return Локальный номер вершины для каждой метки (b, t).
    """
    available = defaultdict(list)
    for cycle in cycles:
        available[len(cycle)].append(cycle)
    numbers = {}
    for first in row:
        b, t = first, next(iter(row[first]))
        if (b, t) in numbers:
            continue
        labels = []
        while True:
            # Поочерёдно меняем вхождение тройки и второй слой.
            x, y = row[b]
            s = y if t == x else x
            labels.extend(((b, t), (b, s)))
            b, t = row[b][s], s
            if b == first:
                break
        numbers.update(zip(labels, available[len(labels)].pop(), strict=True))
    return numbers


def _lift(n, w, cycles, triples):
    """Строит внешнее паросочетание, различая экземпляры кратных троек.

    @param n Число вершин основания.
    @param w Число слоёв.
    @param cycles Циклы дополнения основания.
    @param triples Двукратная система с требуемыми окрестностями во всех слоях.
    @return Межслойные рёбра в сквозной нумерации.
    """
    rows = [defaultdict(dict) for _ in range(w)]
    for t, triple in enumerate(triples):
        for a, b, c in permutations(triple):
            rows[a][b][t] = c
    indices = [_numbering(row, cycles) for row in rows]
    edges = []
    for a, b in combinations(range(w), 2):
        pair = rows[a][b]
        t, s = pair
        # В удвоенной тройке сохраняем номера вхождений на всех трёх переходах.
        images = (t, s) if pair[t] == pair[s] else (s, t)
        for i, j in zip((t, s), images, strict=True):
            edges.append((a * n + indices[a][b, i], b * n + indices[b][a, j]))
    return tuple(edges)


def construct(n, k, w, h):
    """Строит цилиндр диаметра не больше четырёх, сохраняя заданное основание.

    @param n Число вершин основания, равное 2(W−1).
    @param k Степень основания, равная N−3.
    @param w Число слоёв, не меньше четырёх.
    @param h Хорды основания в локальной нумерации.
    @return Межслойные рёбра и статус поиска системы троек, без вывода о полноте.
    """
    if not layer_design.applies(n, k, w, 1):
        raise ValueError("Параметры вне области сведения к тройкам")
    cycles = layer_design.complement_cycles(rebuild(n, k, 1, 0, h))
    lengths = tuple(map(len, cycles))
    triples = layer_design.design(lengths)
    if triples:
        edges = _lift(n, w, cycles, triples)
        return edges, dict(construction="triple_system", design="found", cycles=lengths)
    # При a < b порядковый номер b в списке остальных слоёв у a равен b−1, обратный равен a.
    pairs = _dominating_pairs(cycles)
    edges = tuple(
        (a * n + i, b * n + j)
        for a, b in combinations(range(w), 2)
        for i, j in zip(pairs[b - 1], pairs[a], strict=True)
    )
    status = "impossible" if triples == () else "unknown"
    return edges, dict(construction="dominating_pairs", design=status, cycles=lengths)
