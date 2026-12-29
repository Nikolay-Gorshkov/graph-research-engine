"""Два цилиндра. Независимая проверка рёбер и расстояний."""

from collections import deque

from engine.free_double import edges
from engine.free_model import Spec
from engine.free_witness import check_graph


def _distance(p):
    witness = edges(p)
    assert witness is not None
    d = check_graph(p, witness)
    graph = [set() for _ in range(p.size)]
    for x, y in witness:
        assert x != y and y not in graph[x]
        graph[x].add(y)
        graph[y].add(x)
    diameter = 0
    for start in range(p.size):
        dist = {start: 0}
        queue = deque([start])
        while queue:
            u = queue.popleft()
            for v in graph[u]:
                if v not in dist:
                    dist[v] = dist[u] + 1
                    queue.append(v)
        assert len(dist) == p.size
        diameter = max(diameter, max(dist.values()))
    assert d == diameter
    return d


def test_rotate_factors():
    # Нечётные N с обоими остатками по модулю 4, нечётная сумма Wr
    # с половинным фактором, антипод на чётном числе слоёв.
    for n, k, w, l in (
        (5, 4, 4, 9),
        (7, 4, 3, 10),
        (8, 4, 3, 11),
        (8, 4, 4, 16),
        (10, 5, 3, 12),
        (9, 4, 3, 10),
    ):
        for m in (1, 2):
            assert _distance(Spec(n, k, w, l, 2, m)) == 2


def test_quarter_turn():
    # Полное семейство на малых h с минимальной и максимальной квотой.
    for h in range(3, 9):
        for k in range(3, 2 * h):
            admissible = [
                r for r in range(1, h + 1) if h - 1 <= 2 * (k - r) <= 2 * (h - 1) and not h * (k - r) % 2
            ]
            if admissible:
                threshold = h - max(admissible) + (h + 1) // 2
                for l in {threshold, 2 * h}:
                    assert _distance(Spec(2 * h, k, 2, l, 2, 1)) == 2


def test_guaranteed_matches_graph_and_bfs():
    from engine.free_double import guaranteed, use_cyclic

    for args in (
        (8, 4, 3, 11, 2, 1),  # половинный фактор
        (9, 4, 3, 10, 2, 11),  # циклы Уолецкого
        (8, 3, 2, 5, 2, 2),  # четверть-оборот с дополнительным сдвигом
        (10, 8, 2, 4, 2, 20),  # поправка чётности r
        (6, 5, 2, 6, 2, 12),  # полный блок
    ):
        p = Spec(*args)
        assert not use_cyclic(p)
        assert guaranteed(p) == _distance(p)
    undecided = Spec(10, 8, 2, 3, 2, 1)
    assert use_cyclic(undecided)
    assert guaranteed(undecided) is None
    assert guaranteed(Spec(8, 4, 3, 11, 3, 1)) is None


def test_guaranteed_without_size_limit():
    from engine.free_double import guaranteed

    h = 10**12
    for p in (
        Spec(2 * h, h, 3, 2 * h + 2, 2, 1),
        Spec(2 * h, h // 2 + 1, 2, 3 * h // 2 - 1, 2, h),
    ):
        assert guaranteed(p) == 2
        assert edges(p) is None


def test_single_build():
    for args in (
        (5, 4, 4, 1, 2, 4),
        (7, 4, 4, 3, 2, 2),
        (8, 3, 4, 1, 2, 6),
        (8, 3, 4, 3, 2, 5),
        (12, 3, 2, 3, 2, 3),
        (10, 4, 3, 1, 2, 5),
        (14, 3, 2, 13, 2, 2),
        (16, 3, 4, 1, 2, 64),
    ):
        p = Spec(*args)
        assert edges(p) == edges(p)
        _distance(p)


def test_outside_domain():
    assert edges(Spec(8, 3, 2, 2, 3, 1)) is None
    assert edges(Spec(8, 3, 2, 2)) is None
    assert edges(Spec(10**12, 3, 2, 2, 2, 1)) is None
