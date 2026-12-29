"""Независимая проверка орбит, оснований и первого пакета в реестре."""

from itertools import combinations

import networkx as nx
import pytest

from engine import archive, audit, rules, solver, sparse_layers
from research import compare_speed


def _graph(n, k, w, l, chords, edges):
    """Собирает слои вручную, проверяет простоту, степени, симметрию и диаметр."""
    base = nx.cycle_graph(n)
    base.add_edges_from(chords)
    assert len(chords) * 2 == n * (k - 2)
    assert all(degree == k for _, degree in base.degree)
    assert nx.diameter(base) == rules.bound(n, k)[0]
    graph = nx.Graph()
    for i in range(w):
        graph.add_edges_from((x + i * n, y + i * n) for x, y in base.edges)
    for x, y in edges:
        assert 0 <= x < y < n * w and x // n != y // n
        assert not graph.has_edge(x, y)
        graph.add_edge(x, y)
    assert all(degree == k + l for _, degree in graph.degree)
    assert all(graph.has_edge((x + n) % (n * w), (y + n) % (n * w)) for x, y in edges)
    return nx.diameter(graph)


@pytest.mark.parametrize(
    "case,d",
    [
        ((6, 4, 6, 4), 2),
        ((8, 5, 7, 5), 2),
        ((8, 6, 7, 5), 2),
        ((12, 5, 7, 2), 3),
        ((17, 4, 6, 3), 3),
        ((49, 10, 4, 2), 3),
        ((58, 9, 6, 4), 3),
        ((16, 4, 5, 3), 3),
        ((12, 3, 7, 4), 3),
        ((22, 8, 5, 2), 3),
        ((7, 4, 7, 2), 3),
        ((15, 6, 6, 2), 3),
        ((18, 6, 7, 3), 3),
        ((34, 15, 7, 4), 3),
        ((64, 31, 8, 4), 3),
        ((41, 6, 8, 2), 4),
    ],
)
def test_orbits(case, d):
    h, e = sparse_layers.candidate(*case)
    assert _graph(*case, h, e) == d
    assert sparse_layers.construct(*case, list(map(list, h))) == e


def test_arbitrary_matching():
    # Другой порядок пропусков. Подходит любое паросочетание дополнения.
    missing = {(0, 3), (1, 5), (2, 6), (4, 7)}
    h = [pair for pair in combinations(range(8), 2) if 1 < pair[1] - pair[0] < 7 and pair not in missing]
    e = sparse_layers.construct(8, 6, 7, 5, h)
    assert _graph(8, 6, 7, 5, h, e) == 2


@pytest.mark.parametrize(
    "case,status,d",
    [
        ((6, 4, 6, 4), "MINIMUM", 2),
        ((17, 4, 6, 3), "MINIMUM", 3),
        ((16, 5, 6, 2), "MINIMUM", 3),  # Приоритет ранее найденного подъёма voltage.
        ((41, 6, 8, 2), "MINIMUM", 4),
        ((38, 16, 12, 2), "UPPER", 4),
        ((6, 3, 7, 4), "UPPER", 3),
    ],
)
def test_initial_q(case, status, d, tmp_path):
    record = compare_speed.start(case, solver, archive, audit, tmp_path)
    assert record["status"] == status and record["ub"] == d


def test_no_provisional_candidate():
    assert sparse_layers.candidate(44, 5, 8, 6) is None
    assert sparse_layers.candidate(64, 5, 5, 2) is None


def test_fixed_four_only():
    """Запрет запасного старта для Q не должен повлиять на R с тем же H."""
    case = (13, 4, 7, 2)
    h = sparse_layers._base(*case[:2])
    assert sparse_layers.candidate(*case) is None
    edges = sparse_layers.construct(*case, h)
    assert _graph(*case, h, edges) == 4
    assert sparse_layers.candidate(*case) is None


def test_radius_filter():
    """Среди девяти схем есть несвязный граф и оба возможных диаметра."""
    n, w = 6, 4
    base = nx.cycle_graph(n)
    base.add_edges_from(((0, 2), (1, 4), (3, 5)))
    adj = [[x, *base[x]] for x in range(n)]
    local = [sum(1 << x for x in row) for row in adj]
    seen = set()
    for u in range(w - 1):
        for v in range(w - 1):
            ports = [[] for _ in range(n)]
            graph = nx.Graph()
            for i in range(w):
                graph.add_edges_from((x + i * n, y + i * n) for x, y in base.edges)
            for x in range(n):
                y, d = (x + 1) % n, 1 + (u * x + v) % (w - 1)
                ports[x].append(y + d * n)
                ports[y].append(x + (w - d) * n)
                for i in range(w):
                    graph.add_edge(x + i * n, y + (i + d) % w * n)
            diameter = nx.diameter(graph) if nx.is_connected(graph) else None
            seen.add(diameter)
            for limit in (3, 4):
                expected = diameter if diameter and diameter <= limit else None
                assert sparse_layers._radius(n, w, adj, local, ports, limit) == expected
    assert seen == {3, 4, None}


def test_old_four_bound():
    # Проверяем оценку старого старта для всех чётных L в малой сетке.
    from engine import _native

    for n in range(6, 16):
        for k in range(3, n - 1):
            if n * k % 2:
                continue
            parent = _native.search(n, k, 1, 0, (), (), 0, 2, 0, 0, b"", {})
            for w in range(4, 9):
                for l in range(2, w - 1, 2):
                    if sparse_layers._four_allowed(n, k, w, l):
                        old = _native.search(
                            n, k, w, l, parent["chords"], (), parent["diameter"], 2, 0, 0, b"", {}
                        )
                        assert old["diameter"] >= 4


@pytest.mark.parametrize("case", [(13, 4, 7, 2), (44, 5, 8, 6), (38, 16, 12, 2), (38, 6, 7, 4)])
def test_resume_four(case, tmp_path):
    """После верхней оценки четыре тот же старт не подменяет поиск."""
    from research import benchmark_layers, compare_next

    with archive.writer(tmp_path) as db:
        row = compare_next.measure(db, benchmark_layers, "sparse", *case)
    assert row["ub"] == 4 and not row["proved"]
    assert row["steps"] > 0 and row["final_ub"] <= 4
