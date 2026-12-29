"""Малые экземпляры свободного минимума на независимой полной КНФ.

Каждое ребро каждой копии имеет свою переменную. Связность среднего
уровня проверяется по всем разрезам множества слоёв, радиусы задаются
сразу для всех пар. Упорядочения, правил GRE и отсечений по диаметру
основания в этой модели нет. Решатель Glucose, степени заданы счётчиками.
"""

from itertools import combinations
from time import monotonic

import networkx as nx
import pytest
from pysat.card import CardEnc
from pysat.formula import IDPool
from pysat.solvers import Glucose4

from engine.free_minimum import minimize
from engine.free_model import Spec
from engine.free_sat import decide


def _independent(params, radius, fixed=(), *, require_cycle=True):
    n, k, w, l, c, m = params + (1, 0) * (3 - len(params) // 2)
    mid, size = n * w, n * w * c
    vertices = range(size)
    pool = IDPool()
    edges = {pair: pool.id() for pair in combinations(vertices, 2)}
    clauses = []

    def edge(i, j):
        return edges[min(i, j), max(i, j)]

    for x, y in fixed:
        clauses.append([edge(x, y)])
    if require_cycle:
        for i in vertices:
            clauses.append([edge(i, i // n * n + (i + 1) % n)])
    # Вложенные степени. Равенства копий связывают разные литералы.
    for width, degree in {n: k, mid: k + l, size: k + l + m}.items():
        for i in vertices:
            row = [edge(i, j) for j in vertices if i != j and i // width == j // width]
            clauses.extend(CardEnc.equals(row, degree, vpool=pool).clauses)
        for start in range(width, size, width):
            for i, j in combinations(range(width), 2):
                a, b = edge(i, j), edge(i + start, j + start)
                clauses.extend(([a, -b], [-a, b]))

    # В каждой паре взаимно дополнительных частей выбираем ту, в
    # которой нет последнего слоя. Само колесо связно благодаря циклу.
    for mask in range(1, 1 << (w - 1)):
        clauses.append(
            [
                edge(i, j)
                for i, j in combinations(range(mid), 2)
                if (mask >> (i // n)) % 2 != (mask >> (j // n)) % 2
            ]
        )

    # R_{d+1}(i,j) требует либо R_d(i,j), либо ребро i—v и R_d(v,j).
    # В обратной импликации нет нужды, требуемые пары заданы явно.
    reach = edges
    for _ in range(1, radius):
        following = {}
        for i, j in edges:
            terms = [reach[i, j]]
            for v in vertices:
                if v == i or v == j:
                    continue
                via = pool.id()
                clauses.extend(([-via, edge(i, v)], [-via, reach[min(v, j), max(v, j)]]))
                terms.append(via)
            following[i, j] = pool.id()
            clauses.append(terms + [-following[i, j]])
        reach = following
    clauses.extend([lit] for lit in reach.values())

    with Glucose4(bootstrap_with=clauses) as solver:
        if not solver.solve():
            return None
        model = set(solver.get_model())
        return nx.Graph(pair for pair, lit in edges.items() if lit in model)


@pytest.mark.parametrize(
    ("params", "d"),
    [
        ((12, 3), 3),
        ((5, 4, 4, 1), 3),
        ((6, 3, 3, 1), 3),
        ((4, 3, 2, 1, 3, 1), 3),
        ((4, 3, 3, 2, 2, 2), 2),
        ((6, 3, 2, 2, 2, 2), 2),
    ],
)
def test_three_solvers(params, d):
    p = Spec(*params)
    assert _independent(params, d - 1) is None
    independent = _independent(params, d)
    assert independent is not None and nx.diameter(independent) == d
    assert decide(p, d - 1, monotonic() + 5)[0] == "UNSAT"
    answer, edges, reason = decide(p, d, monotonic() + 5)
    assert answer == "SAT", reason
    assert nx.diameter(nx.Graph(edges)) == d
    result = minimize(p, seconds=5, edges=True)
    assert result["minimum"] == d
    assert nx.diameter(nx.Graph(result["edges"])) == d


def test_nonoptimal_cylinder_still_attains_block_minimum():
    # K₃,₃ и сдвиги 0,2 дают неоптимальный цилиндр. В блоке уже двух
    # межцилиндровых соседей достаточно для достижения общего минимума.
    params = (6, 3, 2, 2)
    fixed = [(i, i + 3) for i in range(3)]
    fixed += [(i, 6 + (i + d) % 6) for i in range(6) for d in (0, 2)]
    assert _independent(params, 2, fixed) is None
    assert _independent(params, 2) is not None
    block = _independent(params + (2, 2), 2, fixed)
    assert block is not None
    assert nx.diameter(block.subgraph(range(12))) == 3
    assert nx.diameter(block) == 2


def test_defect_one_does_not_require_a_hamiltonian_cycle():
    # Из 0 доступны 1+4+4·3=17 концов маршрутов без немедленного
    # возврата. Для 16 вершин диаметра два допустим ровно один повтор.
    # Треугольник через 0 дал бы сразу два повтора, поэтому соседи 0
    # независимы. Вторая сфера имеет одну общую цель двух ветвей.
    # Нумеруем их первыми, не налагая цикла на эту новую нумерацию.
    neighbors = ((5, 6, 7), (5, 8, 9), (10, 11, 12), (13, 14, 15))
    fixed = [(0, i) for i in range(1, 5)]
    fixed += [(i, j) for i, row in enumerate(neighbors, 1) for j in row]
    assert _independent((16, 4), 2, fixed, require_cycle=False) is None
    assert _independent((16, 4), 3) is not None
    assert minimize(Spec(16, 4), seconds=5)["minimum"] == 3


def test_third_copy_shortens_distances_between_first_two():
    # Каждый цилиндр — две K5 с паросочетанием. Оно единственно с
    # точностью до перенумерации. Между каждой парой цилиндров также
    # будет лишь одно паросочетание, но пути через третий меняют ответ.
    base = (5, 4, 2, 1)
    fixed = [(i, i + 5) for i in range(5)]
    assert _independent(base + (2, 1), 2, fixed) is None
    assert minimize(Spec(*base, 2, 1), seconds=1)["minimum"] == 3
    for (a, b), permutation in zip(
        combinations(range(3), 2),
        (
            (3, 6, 2, 4, 5, 9, 0, 8, 7, 1),
            (4, 5, 3, 2, 6, 7, 1, 9, 8, 0),
            (1, 0, 7, 8, 9, 5, 6, 4, 2, 3),
        ),
    ):
        fixed.extend((10 * a + i, 10 * b + j) for i, j in enumerate(permutation))
    graph = _independent(base + (3, 2), 2, fixed)
    assert graph is not None and nx.diameter(graph) == 2
    assert nx.diameter(graph.subgraph(range(20))) == 3
    assert minimize(Spec(*base, 3, 2), seconds=0)["lb"] == 2


def test_block_starting_graphs():
    """Входные записи содержат только рёбра. Минимум проверяем независимо."""
    import json
    from pathlib import Path

    from engine.free_witness import check_graph

    path = Path(__file__).resolve().parents[1] / "research" / "inputs" / "free_blocks.jsonl"
    seen = set()
    for line in path.read_text(encoding="utf-8").splitlines():
        record = json.loads(line)
        assert set(record) == {"params", "edges"}
        args = tuple(record["params"])
        assert len(args) == 6 and args not in seen
        seen.add(args)
        p = Spec(*args)
        edges = record["edges"]
        assert edges == sorted(edges) and all(0 <= i < j < p.size for i, j in edges)
        graph = nx.Graph(edges)
        assert graph.number_of_edges() == len(edges) == p.size * p.degree // 2
        for start in range(0, p.size, p.n):
            assert all(graph.has_edge(start + i, start + (i + 1) % p.n) for i in range(p.n))
        for width, degree in ((p.n, p.k), (p.n * p.w, p.k + p.l), (p.size, p.degree)):
            template = graph.subgraph(range(width))
            assert nx.is_connected(template)
            assert all(d == degree for _, d in template.degree)
            for start in range(width, p.size, width):
                copy = graph.subgraph(range(start, start + width))
                assert copy.number_of_edges() == template.number_of_edges()
                assert all(copy.has_edge(start + i, start + j) for i, j in template.edges)

        # Ни один из девяти блоков не полон. При M=1 нет пути из двух
        # переходов между цилиндрами, поэтому вне исходной копии можно
        # достичь за два шага не более 1+2(K+L) вершин.
        assert p.degree < p.size - 1
        d = 3 if p.m == 1 and p.n * p.w * (p.c - 1) > 1 + 2 * (p.k + p.l) else 2
        assert nx.diameter(graph) == check_graph(p, edges) == d
        result = minimize(p, seconds=2, edges=True)
        assert result["minimum"] == result["witness_diameter"] == d, args
        assert not result["checks"], args  # Стартовый граф уже достигает нижней границы.
        assert check_graph(p, result["edges"]) == nx.diameter(nx.Graph(result["edges"])) == d

    assert {
        (5, 4, 2, 1, 3, 2),
        (5, 4, 2, 2, 4, 1),
        (6, 5, 3, 2, 2, 2),
        *((6, k, 2, 6 - k, c, m) for k in (3, 4) for c, m in ((2, 1), (3, 2), (3, 3))),
    } <= seen
