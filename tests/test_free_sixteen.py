"""Проверки запрета и достижимости диаметра три на двух колёсах по 16 вершин."""

import networkx as nx

from engine import free_sixteen as proof
from engine.free_model import Spec
from engine.free_witness import check_graph


def _labelled(left):
    """Без выбора короткой хорды и без отсечения циклов с двумя хордами."""
    if not left:
        yield ()
        return
    x = min(left)
    for y in left - {x}:
        if 4 <= y - x <= 12:
            for tail in _labelled(left - {x, y}):
                yield ((x, y),) + tail


def _reference():
    vertices = frozenset(range(16))
    for matching in _labelled(vertices):
        partner = [0] * 16
        for x, y in matching:
            partner[x], partner[y] = y, x
        rows = [{(x - 1) % 16, (x + 1) % 16, partner[x]} for x in range(16)]
        if all(len({x} | row | set().union(*(rows[j] for j in row))) == 10 for x, row in enumerate(rows)):
            yield tuple(partner)


def test_all_labelled_wheels():
    covered = set()
    for partner in proof._wheels():
        orbit = set()
        for start in range(16):
            for direction in (1, -1):
                order = [(start + i * direction) % 16 for i in range(16)]
                orbit.add(tuple(order.index(partner[i]) for i in order))
        assert partner == min(orbit)
        assert not covered.intersection(orbit)
        covered.update(orbit)
    assert covered == set(_reference())
    assert len(covered) == 8002


def _can_pair(vertices, far):
    """Возможны ли три непересекающиеся пары без анализа вынужденных троек?"""
    if not vertices:
        return True
    x = min(vertices)
    return any(_can_pair(vertices - {x, y}, far) for y in vertices & far[x])


def test_local_matchings():
    for partner in proof._wheels():
        graph = nx.cycle_graph(16)
        graph.add_edges_from(enumerate(partner))
        far = [set(graph) - set(nx.single_source_shortest_path_length(graph, x, cutoff=2)) for x in graph]
        assert all(len(row) == 6 for row in far)
        # Тройки через x должны разбить его шестерых дальних соседей
        # на три пары, каждая из которых тоже является дальним ребром.
        assert any(not _can_pair(row, far) for row in far)
        assert proof._far(partner) == [sum(1 << v for v in row) for row in far]
    assert proof._proof() == (285, 3, True)
    assert proof.excluded(Spec(16, 3, 2, 3))
    for other in (Spec(16, 3), Spec(16, 3, 2, 4), Spec(16, 4, 2, 3), Spec(16, 3, 2, 3, 2, 1)):
        assert not proof.excluded(other)


def test_three_steps_suffice():
    graph = nx.Graph()
    for origin in (0, 16):
        nx.add_cycle(graph, range(origin, origin + 16))
        graph.add_edges_from((origin + i, origin + i + 8) for i in range(8))
    graph.add_edges_from((i, 16 + (i + s) % 16) for i in range(16) for s in (0, 1, 3))
    assert nx.diameter(graph) == check_graph(Spec(16, 3, 2, 3), list(graph.edges)) == 3
