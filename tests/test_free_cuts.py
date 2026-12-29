"""Запрет для свободного цилиндра и независимый свидетель точности."""

import networkx as nx

from engine.free_cuts import _proof, excluded
from engine.free_model import Spec


def test_exhaustion():
    assert _proof() == (196, 14, True)
    assert excluded(Spec(12, 3, 3, 1))
    for p in (Spec(10, 3, 3, 1), Spec(12, 4, 3, 1), Spec(12, 3, 3, 2), Spec(12, 3, 3, 1, 2, 1)):
        assert not excluded(p)


def test_four_steps_suffice():
    graph = nx.Graph()
    for layer in range(3):
        start = 12 * layer
        nx.add_cycle(graph, range(start, start + 12))
        for i in range(6):
            graph.add_edge(start + i, start + i + 6)
            graph.add_edge(start + 2 * i, (start + 12) % 36 + 2 * i + 1)
    assert all(degree == 4 for _, degree in graph.degree)
    assert nx.diameter(graph) == 4
