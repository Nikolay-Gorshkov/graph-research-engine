"""Конечные свидетели главы 3. Измеряем расстояния без решателя."""

from collections import deque
from itertools import combinations

import pytest

from engine.cylinder_packing import packing_edges
from engine.cylinder_twins import antipodal_edges, twin_edges
from engine.free_cylinder import cylinder_bounds
from engine.free_minimum import minimize
from engine.free_model import Spec
from engine.free_witness import check_graph


def _diameter(n, edges):
    adj = [set() for _ in range(n)]
    for x, y in edges:
        assert 0 <= x < y < n and y not in adj[x]
        adj[x].add(y)
        adj[y].add(x)
    diameter = 0
    for start in range(n):
        queue, dist = deque([start]), {start: 0}
        while queue:
            x = queue.popleft()
            for y in adj[x]:
                if y not in dist:
                    queue.append(y)
                    dist[y] = dist[x] + 1
        assert len(dist) == n
        diameter = max(diameter, max(dist.values()))
    return diameter


def _base(p, edges):
    return [(x, y) for x, y in edges if y < p.n]


def test_optimal_cylinder_on_suboptimal_wheel():
    p = Spec(8, 3, 2, 2)
    result = minimize(p, edges=True)
    assert result["checks"] == [] and result["minimum"] == 2
    edges = result["edges"]
    assert len(edges) == 40
    assert _diameter(p.size, edges) == 2
    assert _diameter(p.n, _base(p, edges)) == 3
    # Колесо с противоположными хордами имеет диаметр два.
    better = [(i, j) for i, j in combinations(range(8), 2) if j - i in (1, 4, 7)]
    assert _diameter(8, better) == 2


def test_three_layers_all_residues():
    for k in range(3, 27):
        p = Spec(2 * k + 2, k, 3, 2)
        (bound,) = cylinder_bounds(p)
        edges = bound.builder(p)
        assert _diameter(p.n, _base(p, edges)) == 2
        expected = 2 if k % 4 in (3, 0) else 3
        assert bound.lo == bound.hi == check_graph(p, edges) == _diameter(p.size, edges) == expected


def test_supplement_every_remainder():
    # Каждый остаток при чётном и нечётном числе слоёв.
    for w in (3, 4, 5, 6):
        for l in range(w - 1, 8 * (w - 1) + 1):
            p = Spec(8, 3, w, l)
            assert check_graph(p, twin_edges(p)) == 2
            if l >= 2 * (w - 1):
                edges = antipodal_edges(p)
                assert check_graph(p, edges) == 2
                assert _diameter(p.n, _base(p, edges)) == 3


@pytest.mark.parametrize("w,c", [(2, 2), (3, 3), (4, 3), (5, 2)])
def test_twins_across_cylinders(w, c):
    n, k = 10, 4
    for m in (w * (c - 1), w * (c - 1) + 1, n * w * (c - 1) - 1, n * w * (c - 1)):
        p = Spec(n, k, w, w, c, m)
        edges = twin_edges(p)
        assert _diameter(p.size, edges) == check_graph(p, edges) == 2


def test_respect_hypotheses():
    assert twin_edges(Spec(8, 3, 2, 1)) is None
    assert twin_edges(Spec(12, 5, 4, 3)) is None
    assert twin_edges(Spec(16, 7, 5, 3)) is None
    assert twin_edges(Spec(16, 7, 5, 4, 3, 9)) is None
    assert antipodal_edges(Spec(10, 4, 4, 5)) is None
    assert packing_edges(Spec(84, 82, 42, 39)) is None
    assert packing_edges(Spec(84, 83, 42, 41)) is None


@pytest.mark.parametrize("w", [42, 43])
def test_construct_centers_and_check_missing_pairs(w):
    # Вторая строка таблицы §3.5 и классы неодинаковой величины.
    n = 84
    p = Spec(n, n - 1, w, w - 3)
    (bound,) = cylinder_bounds(p)
    edges = bound.builder(p)
    assert bound.lo == bound.hi == check_graph(p, edges) == 2
    adj = [set() for _ in range(p.size)]
    for x, y in edges:
        if x // n != y // n:
            adj[x].add(y)
            adj[y].add(x)
    contacts = [{y // n for y in row} for row in adj]
    missed = 0
    for i, j in combinations(range(w), 2):
        left = [x for x in range(i * n, (i + 1) * n) if j not in contacts[x]]
        right = [x for x in range(j * n, (j + 1) * n) if i not in contacts[x]]
        missed += len(left) * len(right)
        assert all(not adj[x].isdisjoint(adj[y]) for x in left for y in right)
    assert missed == w * 3 * (7 * 4) ** 2
