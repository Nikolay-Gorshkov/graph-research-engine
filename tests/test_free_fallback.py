"""Независимый перебор малых множеств рёбер и проверка свободных оснований."""

from collections import Counter
from itertools import combinations, permutations

import pytest

from engine import free_fallback as fallback
from engine.free_model import Spec
from engine.free_witness import check_graph


def _direct(order, width, quota):
    """Перебираем подмножества без дополнения и отсечений по префиксу."""
    allowed = []
    for u, v in combinations(range(order), 2):
        if width:
            if u // width != v // width:
                allowed.append((u, v))
        elif v - u not in (1, order - 1):
            allowed.append((u, v))
    for edges in combinations(allowed, order * quota // 2):
        degree = [0] * order
        for u, v in edges:
            degree[u] += 1
            degree[v] += 1
        if degree != [quota] * order:
            continue
        if width:
            # Основания связны. Достаточно проверки на их номерах.
            reached = {0}
            while True:
                previous = len(reached)
                for u, v in edges:
                    a, b = u // width, v // width
                    if a in reached or b in reached:
                        reached.update((a, b))
                if len(reached) == previous:
                    break
            if len(reached) * width != order:
                continue
        yield edges


@pytest.mark.parametrize(
    ("order", "width", "quotas"),
    [
        (4, 0, (1,)),
        (6, 0, (1, 2, 3)),
        (7, 0, (1, 2, 4)),
        (8, 0, (1, 4)),
        (6, 3, (1, 2, 3)),
        (6, 2, (1, 2, 3, 4)),
        (8, 2, (1, 5)),  # четыре копии, включая несвязные подмножества
    ],
)
def test_all_factors_match_direct_subsets(order, width, quotas):
    for quota in quotas:
        actual = [tuple(edges) for edges in fallback._factors(order, width, quota, None)]
        assert len(actual) == len(set(actual))
        assert set(actual) == set(_direct(order, width, quota))


@pytest.mark.parametrize(
    ("p", "lower", "upper"),
    [
        (Spec(4, 3), 0, 1),
        (Spec(8, 3), 1, 2),
        (Spec(10, 3), 2, 3),
        (Spec(6, 3, 2, 1), 1, 2),
        (Spec(4, 3, 3, 1), 2, 3),
        (Spec(4, 3, 2, 4, 2, 1), 1, 2),
        (Spec(4, 3, 2, 1, 2, 8), 1, 2),
        (Spec(4, 3, 2, 4, 2, 8), 0, 1),
    ],
)
def test_free_decision(p, lower, upper):
    status, witness, reason = fallback.decide(p, lower, None)
    assert status == "UNSAT" and witness is None and reason
    status, witness, reason = fallback.decide(p, upper, None)
    assert status == "SAT" and reason
    assert len(witness) == p.size * p.degree // 2
    assert check_graph(p, witness) == upper


def test_all_block_bases_include_nonoptimal_cylinders():
    # 4 колеса и 6! паросочетаний. Полная внешняя квота не оставляет
    # выбора связей между цилиндрами. Везде обязаны совпадать обе копии.
    p = Spec(6, 3, 2, 1, 2, 12)
    cylinder = Spec(6, 3, 2, 1)
    diameters = Counter()
    seen = set()
    for edges in fallback._graphs(p, None):
        first = [(u, v) for u, v in edges if v < 12]
        second = [(u - 12, v - 12) for u, v in edges if u >= 12]
        assert first == second
        assert {(u, v) for u, v in first if v < 6} == {(u - 6, v - 6) for u, v in first if u >= 6}
        seen.add(frozenset(first))
        diameters[check_graph(cylinder, first)] += 1
    assert len(seen) == 2880
    assert diameters == {2: 108, 3: 2772}


def test_all_cylinder_bases_include_nonoptimal_wheels():
    p = Spec(8, 3, 2, 8)
    wheel = Spec(8, 3)
    diameters = Counter(
        check_graph(wheel, [(u, v) for u, v in edges if v < 8]) for edges in fallback._graphs(p, None)
    )
    assert diameters == {2: 13, 3: 18}


@pytest.mark.parametrize("p", [Spec(4, 3, 4, 1, 2, 16), Spec(4, 3, 2, 4, 4, 1)])
def test_connected_cylinder_and_block(p):
    # При четырёх копиях начальное заполнение только попарно (0,1) и
    # (2,3) даёт две компоненты, даже если итоговый блок был бы связным.
    edges = next(fallback._graphs(p, None))
    check_graph(p, edges)
    cylinder = Spec(p.n, p.k, p.w, p.l)
    check_graph(cylinder, [(u, v) for u, v in edges if v < cylinder.size])


def test_depth_does_not_depend_on_python_recursion_limit():
    edges = next(fallback._factors(2400, 1200, 1, None))
    assert len(edges) == 1200
    assert {v for edge in edges for v in edge} == set(range(2400))


@pytest.mark.parametrize("p", [Spec(8, 3, 2, 1), Spec(6, 3, 2, 1, 2, 1)])
def test_external_walks_exclude_diameter_two_despite_moore_bound(p, monkeypatch):
    # Обычная оценка Мура не исключает диаметр два. Вне основания же
    # можно достичь не более 7 из 8 или 9 из 12 вершин соответственно.
    assert 1 + p.degree**2 >= p.size
    monkeypatch.setattr(fallback, "_graphs", lambda *_: pytest.fail("Перебор избыточен"))
    assert fallback.decide(p, 2, None)[:2] == ("UNSAT", None)


def test_deadline_before_and_during_enumeration(monkeypatch):
    p = Spec(10, 3)
    monkeypatch.setattr(fallback, "monotonic", lambda: 10.0)
    assert fallback.decide(p, 2, 10.0)[:2] == ("UNKNOWN", None)
    ticks = iter(range(1000))
    monkeypatch.setattr(fallback, "monotonic", lambda: next(ticks))
    assert fallback.decide(p, 2, 60.0)[:2] == ("UNKNOWN", None)
    assert fallback.decide(p, 2, None)[:2] == ("UNSAT", None)


def test_packing_matches_direct_permutations():
    possible = []
    for graph in fallback._graphs(Spec(6, 3), None):
        missing = set(combinations(range(6), 2)) - set(graph)
        feasible = any(
            all(tuple(sorted((image[x], image[y]))) not in missing for x, y in missing)
            for image in permutations(range(6))
        )
        possible.append(feasible)
        edges = fallback._partners(6, graph, None)
        assert (edges is not None) == feasible
        if edges is not None:
            assert check_graph(Spec(6, 3, 2, 1), edges) == 2
    assert Counter(possible) == {True: 3, False: 1}


def test_packing_skips_isomorphic_bases(monkeypatch):
    graphs = fallback._graphs
    seen = 0

    def counted(base, deadline):
        nonlocal seen
        assert base == Spec(5, 4, 2, 1)
        for graph in graphs(base, deadline):
            seen += 1
            yield graph

    monkeypatch.setattr(fallback, "_graphs", counted)
    assert fallback.decide(Spec(5, 4, 2, 1, 2, 1), 2, None)[:2] == ("UNSAT", None)
    assert seen == 1
    # Контроль без сокращения по изоморфизму всех 5! соединений двух клик.
    assert Counter(fallback._partners(10, g, None) is None for g in graphs(Spec(5, 4, 2, 1), None)) == {
        True: 120
    }


def test_impossible_list_size_does_not_imply_unsat():
    n = 10**30
    assert fallback.decide(Spec(n, n - 1), 1, None)[:2] == ("UNKNOWN", None)
    assert fallback.decide(Spec(n, 3), 2, None)[:2] == ("UNSAT", None)


def test_deadline_while_making_cycle(monkeypatch):
    ticks = iter(range(100))
    monkeypatch.setattr(fallback, "monotonic", lambda: next(ticks))
    monkeypatch.setattr(fallback, "_factors", lambda *_: pytest.fail("Цикл должен быть прерван"))
    assert fallback.decide(Spec(10000, 3), 20, 4)[:2] == ("UNKNOWN", None)
