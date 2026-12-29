"""Независимые проверки порога для опоры диаметра три."""

from collections import Counter
from itertools import combinations

import networkx as nx
import pytest
from pysat.card import CardEnc
from pysat.formula import IDPool
from pysat.solvers import Solver

from engine import layer_blocks, layer_far, rules


def lift(n, w, edges):
    """Распределяет концы рёбер по полным слоям без кода GRE."""
    graph = nx.Graph()
    cursor = [a * n for a in range(w)]
    for a in range(w):
        graph.add_edges_from(combinations(range(a * n, a * n + n), 2))
    for a, b in edges:
        graph.add_edge(cursor[a], cursor[b])
        cursor[a] += 1
        cursor[b] += 1
    assert cursor == [(a + 1) * n for a in range(w)]
    return graph


@pytest.mark.parametrize("n", range(4, 26))
def test_extremal(n):
    """Проверяет степени и все расстояния опоры, для малых N ещё и полный подъём."""
    w = layer_far.limit(n)
    edges = layer_far.support(n, w)
    assert edges == layer_far.support(n, w)
    assert layer_far.support(n, min(2 * n, w - 1)) is None and layer_far.support(n, w + 1) is None
    assert all(0 <= a < b < w for a, b in edges)
    assert Counter(i for e in edges for i in e) == {i: n for i in range(w)}
    graph = nx.Graph(edges)
    assert nx.is_connected(graph)
    far = [
        (a, b, d)
        for a, row in nx.all_pairs_shortest_path_length(graph)
        for b, d in row.items()
        if a < b and d > 2
    ]
    assert far == [(0, 1, 3)]
    assert all(graph.has_edge(i, j) for i in graph[0] for j in graph[1])
    if n <= 12:
        assert nx.diameter(lift(n, w, edges)) == 5


def sat_witness(n, w):
    """Ищет произвольную подходящую опору без использования экстремальной оценки."""
    pool = IDPool()

    def edge(i, j, t=0):
        """Переменная наличия как минимум t+1 рёбер между слоями."""
        return pool.id((min(i, j), max(i, j), t))

    vertices = range(w)
    with Solver(name="cadical195") as solver:
        for i, j in combinations(vertices, 2):
            for t in range(1, n):
                solver.add_clause([-edge(i, j, t), edge(i, j, t - 1)])
        for i in vertices:
            lits = [edge(i, j, t) for j in vertices if j != i for t in range(n)]
            solver.append_formula(CardEnc.equals(lits, bound=n, vpool=pool).clauses)

        # Выбираем пару на расстоянии хотя бы три, пока без её окрестностей.
        solver.add_clause([-edge(0, 1)])
        for k in range(2, w):
            solver.add_clause([-edge(0, k), -edge(1, k)])
        for i, j in combinations(vertices, 2):
            short = pool.id(("short", i, j))
            clause = [-short, edge(i, j)]
            for k in vertices:
                if k in (i, j):
                    continue
                via = pool.id(("via", i, j, k))
                clause.append(via)
                solver.add_clause([-via, edge(i, k)])
                solver.add_clause([-via, edge(j, k)])
            solver.add_clause(clause)
            for a in vertices:
                if a == i:
                    continue
                for b in vertices:
                    if b == j or b == a:
                        continue
                    # Для дальних i,j обязательны все связи между их соседями.
                    solver.add_clause([short, -edge(i, a), -edge(j, b), edge(a, b)])

        # У 0 и 1 непересекающиеся множества соседей. Переименовываем их в два
        # подряд идущих интервала. Степень 1 в простой опоре изолировала бы пару.
        for a in range(2, n + 1):
            for b in range(a, n + 1):
                if 2 + a + b > w:
                    continue
                assumptions = []
                for k in range(2, w):
                    assumptions.extend(
                        (
                            edge(0, k) if k < 2 + a else -edge(0, k),
                            edge(1, k) if 2 + a <= k < 2 + a + b else -edge(1, k),
                        )
                    )
                if solver.solve(assumptions=assumptions):
                    model = set(solver.get_model())
                    return [
                        (i, j)
                        for i, j in combinations(vertices, 2)
                        for t in range(n)
                        if edge(i, j, t) in model
                    ]
    return None


@pytest.mark.parametrize("n,w", [(4, 6), (4, 7), (4, 8), (5, 8), (5, 10), (6, 12), (6, 13), (6, 14)])
def test_sat_boundary(n, w):
    """Ищет контрпример у порога и за ним, проверяет найденный подъём полным BFS."""
    edges = sat_witness(n, w)
    assert bool(edges) == (w <= layer_far.limit(n))
    if edges:
        assert nx.shortest_path_length(nx.Graph(edges), 0, 1) == 3
        assert nx.diameter(lift(n, w, edges)) == 5


@pytest.mark.parametrize("n", range(8, 46))
def test_interval(n):
    """Проверяет все промежуточные числа слоёв в нативном диапазоне NW≤4096."""
    for w in range(2 * n + 1, min(layer_far.limit(n), 4096 // n) + 1):
        edges = layer_far.support(n, w)
        if n * w % 2:
            assert edges is None
            continue
        assert edges and len(edges) * 2 == n * w
        assert all(0 <= a < b < w for a, b in edges)
        assert Counter(i for e in edges for i in e) == {i: n for i in range(w)}
        adj = [set() for _ in range(w)]
        for a, b in edges:
            adj[a].add(b)
            adj[b].add(a)
        assert 1 not in adj[0] and adj[0].isdisjoint(adj[1])
        assert all(adj[1] <= adj[a] for a in adj[0])
        for a in range(w):
            seen = {a} | adj[a]
            for b in adj[a]:
                seen.update(adj[b])
            assert len(seen) == w - int(a < 2)
        assert rules.bound(n, n - 1, w, 1, 1)[0] == 5


@pytest.mark.parametrize("n,w", [(8, 17), (8, 18), (8, 19), (9, 20), (9, 22)])
def test_partial_board(n, w):
    """Проверяет прямой подъём и штатное конструирование на малых неполных досках."""
    assert nx.diameter(lift(n, w, layer_far.support(n, w))) == 5
    external = layer_blocks.construct(n, n - 1, w, ())
    graph = nx.Graph(external)
    for start in range(0, n * w, n):
        graph.add_edges_from(combinations(range(start, start + n), 2))
    assert nx.diameter(graph) == 5
