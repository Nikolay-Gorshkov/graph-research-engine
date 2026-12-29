"""Цилиндры при N=2W−1, K=N−3 и L=1. См. docs/layer_odd.md."""

from itertools import combinations

from . import layer_design, layer_lift
from .verify import rebuild


def _bose(q):
    """Перечисляет тройки системы Штейнера на Z_q × Z_3 при нечётном q."""
    for x in range(q):
        yield 3 * x, 3 * x + 1, 3 * x + 2
    for x, y in combinations(range(q), 2):
        z = (x + y) * ((q + 1) // 2) % q
        for i in range(3):
            yield 3 * x + i, 3 * y + i, 3 * z + (i + 1) % 3


def _squares(w):
    """Удаляет точку W и разворачивает оставшиеся тройки в квадраты дополнения."""
    offset = [3] * w
    for triple in _bose((w + 1) // 3):
        if w in triple:
            a, b = sorted(set(triple) - {w})
            for i in range(3):
                yield a, i, b, i
            continue
        ports = {}
        for a in triple:
            b, c = sorted(set(triple) - {a})
            i = offset[a]
            # Две метки одной тройки. Отсутствуют рёбра 0–3 и 1–2.
            ports[a, b] = (i, i + 1)
            ports[a, c] = (i + 3, i + 2)
            offset[a] += 4
        for a, b in combinations(sorted(triple), 2):
            for i, j in zip(ports[a, b], ports[b, a], strict=True):
                yield a, i, b, j


def _insert(w, triples):
    """Вставляет вершину в цикл дополнения на ребре группы с партнёром a XOR 1."""
    m = 2 * w - 2
    edges = layer_lift._lift(m, w, [range(m)], triples)
    # В каждом слое переносим нужное ребро в {m−1,0}.
    cut = [[] for _ in range(w)]
    for x, y in edges:
        a, i = divmod(x, m)
        b, j = divmod(y, m)
        if a ^ b == 1:
            cut[a].append(i)
            cut[b].append(j)
    starts = [i if (i - j) % m == 1 else j for i, j in cut]
    for x, y in edges:
        a, i = divmod(x, m)
        b, j = divmod(y, m)
        yield a, (i - starts[a]) % m, b, (j - starts[b]) % m
    for a in range(0, w, 2):
        yield a, m, a + 1, m


def candidate(w):
    """Строит оптимальные колесо и цилиндр для чётного числа слоёв W ≥ 4.

    @param w Число слоёв.
    @return Пара из хорд и внешних рёбер либо None при отсутствии конструкции.
    """
    if w < 4 or w % 2:
        return None
    n = 2 * w - 1
    if w % 3 == 2:
        cycles = [range(3), *(range(i, i + 4) for i in range(3, n, 4))]
        edges = _squares(w)
    else:
        triples = layer_design.design((n - 1,))
        if not triples:
            return None
        cycles = [range(n)]
        edges = _insert(w, triples)
    # Удвоение номеров по нечётному модулю сохраняет выделенный цикл колеса.
    labels = [2 * i % n for i in range(n)]
    missing = {
        tuple(sorted((labels[cycle[t - 1]], labels[i]))) for cycle in cycles for t, i in enumerate(cycle)
    }
    h = tuple((i, j) for i, j in combinations(range(n), 2) if 1 < j - i < n - 1 and (i, j) not in missing)
    external = tuple((a * n + labels[i], b * n + labels[j]) for a, i, b, j in edges)
    return h, external


def fallback(n, w, h):
    """Строит цилиндр диаметра не более четырёх на данном основании.

    @param n Порядок основания, равный 2W−1.
    @param w Чётное число слоёв от четырёх.
    @param h Хорды колеса степени N−3.
    @return Кортеж внешних рёбер в сквозной нумерации.
    """
    if w < 4 or w % 2 or n != 2 * w - 1:
        raise ValueError("Нужны чётное W ≥ 4 и N=2W−1")
    cycles = list(layer_design.complement_cycles(rebuild(n, n - 3, 1, 0, h)))
    odd = cycles.pop(next(i for i, cycle in enumerate(cycles) if len(cycle) % 2))
    pairs = layer_lift._dominating_pairs(cycles)
    # В треугольнике берём все вершины. В более длинном цикле первые
    # две уже образуют хорошую пару, к которой добавляем третью вершину.
    triple = odd[:3]
    pairs.extend(zip(odd[3::2], odd[4::2], strict=True))
    # Соседние слои 2i и 2i+1 получают тройку, каждый другой слой — очередную пару.
    free = [iter(pairs) for _ in range(w)]
    edges = []
    for a, b in combinations(range(w), 2):
        x, y = (triple, triple) if a ^ b == 1 else (next(free[a]), next(free[b]))
        edges.extend((a * n + i, b * n + j) for i, j in zip(x, y, strict=True))
    return tuple(edges)
