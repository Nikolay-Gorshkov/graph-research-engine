"""Независимая проверка трёх выборок за пределами контрольной сетки.

Запуск из корня репозитория
    .venv/bin/python -m research.check_v13_random > scratch/random_v13.json
    .venv/bin/python -m research.check_v13_random --seed 20261231 > scratch/random_holdout_v13.json

Фиксированы генератор, порядок вызовов и размер выборок. Отбор использует
только условия допустимости и порядки графов, без обращения к решателю.
Открытый интервал допустим. Отсутствие запрошенного графа прерывает проверку.
Первая выборка использовалась и при доработке построений. Вторая оставлена
для независимого контроля. Неполные результаты могут зависеть от лимита времени.
"""

import argparse
import json
from random import Random

import networkx as nx

from engine.free_minimum import minimize
from engine.free_model import Spec

SEED = 20261230
COUNT = 24
SECONDS = 1.0


def sample(seed=SEED, count=COUNT):
    rng = Random(seed)
    for stage in (1, 2, 3):
        seen = set()
        while len(seen) < count:
            w = rng.randint(2, 6) if stage >= 2 else 1
            c = rng.randint(2, 4) if stage == 3 else 1
            n = rng.randint((257, 19, 7)[stage - 1], (304, 55, 24)[stage - 1])
            size = n * w * c
            if not (256, 96, 64)[stage - 1] < size <= (304, 212, 180)[stage - 1]:
                continue
            k = rng.randint(3, n - 1)
            l = rng.randint(1, n * (w - 1)) if w > 1 else 0
            m = rng.randint(1, n * w * (c - 1)) if c > 1 else 0
            params = (n, k, w, l, c, m)
            if params in seen or n * k % 2 or n * w * l % 2 or size * m % 2:
                continue
            seen.add(params)
            yield params


def inspect(params, edges):
    """Восстановить подграфы по идентификаторам и вычислить все эксцентриситеты."""
    n, k, w, l, c, m = params
    span = n * w
    size = span * c
    if edges is None or 2 * len(edges) != size * (k + l + m):
        raise ValueError(f"{params}: нет графа или неверно число рёбер")
    graph = nx.Graph()
    graph.add_nodes_from(range(size))
    for x, y in edges:
        if type(x) is not int or type(y) is not int or x not in graph or y not in graph or x == y:
            raise ValueError(f"{params}: недопустимое ребро {(x, y)}")
        graph.add_edge(x, y)
    if graph.number_of_edges() != len(edges):
        raise ValueError(f"{params}: повтор ребра")

    for offset in range(0, size, n):
        if any(not graph.has_edge(offset + x, offset + (x + 1) % n) for x in range(n)):
            raise ValueError(f"{params}: пропущено ребро цикла колеса {offset // n}")
    # Равенство степеней во вложенных подграфах проверяет и их разности K, L и M.
    for width, degree in ((n, k), (span, k + l), (size, k + l + m)):
        reference = None
        for offset in range(0, size, width):
            copy = graph.subgraph(range(offset, offset + width))
            if not nx.is_connected(copy) or any(d != degree for _, d in copy.degree):
                raise ValueError(f"{params}: нарушена связность или степень при ширине {width}")
            local = {(min(x, y) - offset, max(x, y) - offset) for x, y in copy.edges}
            if reference is not None and local != reference:
                raise ValueError(f"{params}: различаются копии порядка {width}")
            reference = local
    return max(max(row.values()) for _, row in nx.all_pairs_shortest_path_length(graph))


def distance_bound(params):
    """Число доступных целей за два шага, без вызова процедур GRE."""
    n, k, w, l, c, m = params
    size = n * w * c
    degree = k + l + m
    if degree == size - 1:
        return 1
    # В другой цилиндр ведут M одиночных шагов и до 2M(K+L) смешанных.
    # До M(M−1) пар внешних шагов приходится делить между целями внутри
    # и вне цилиндра. При C=2 все такие пары возвращаются в свою копию.
    outside = max(0, n * w * (c - 1) - m * (1 + 2 * (k + l)))
    inside = max(0, n * (w - 1) - l * (2 * k + l))
    if size > 1 + degree**2 or outside + inside > m * (m - 1) or (c == 2 and outside):
        return 3
    return 2


def check(params):
    result = minimize(Spec(*params), edges=True, seconds=SECONDS)
    diameter = inspect(params, result["edges"])
    lower = distance_bound(params)
    lo, hi = result["lb"], result["ub"]
    if not lo <= hi == diameter == result["witness_diameter"] or diameter < lower:
        raise ValueError(f"{params}: несовместимые оценки {lo}, {hi}, {lower} и диаметр {diameter}")
    exact = lo == hi
    if result["proved"] != exact or result["minimum"] != (lo if exact else None):
        raise ValueError(f"{params}: неверный статус доказательства")
    return dict(params=params, lb=lo, ub=hi, diameter=diameter, independent_lb=lower)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--seed", type=int, default=SEED)
    seed = parser.parse_args().seed
    rows = [check(params) for params in sample(seed)]
    data = dict(
        seed=seed,
        seconds=SECONDS,
        checked=len(rows),
        proved=sum(row["lb"] == row["ub"] for row in rows),
        certified=sum(row["independent_lb"] == row["diameter"] for row in rows),
        rows=rows,
    )
    print(json.dumps(data, indent=2))


if __name__ == "__main__":
    main()
