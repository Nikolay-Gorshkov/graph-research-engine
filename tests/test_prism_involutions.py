"""Проверки конструкций с неполным двухшаговым покрытием колеса."""

import networkx as nx
import pytest

from engine.free_minimum import minimize
from engine.free_model import Spec
from engine.free_witness import check_graph
from engine.prism_involutions import candidate


@pytest.mark.parametrize("n,k,l", [(30, 6, 4), (40, 7, 4), (55, 8, 6)])
def test_two_transitions_complete_coverage(n, k, l):
    p = Spec(n, k, 2, l)
    edges = candidate(p)
    assert check_graph(p, edges) == 2
    graph = nx.Graph(edges)
    assert nx.diameter(graph) == 2
    assert nx.diameter(graph.subgraph(range(n))) > 2


def test_free_minimum_uses_cyclic_candidate():
    p = Spec(55, 8, 2, 6)
    result = minimize(p, edges=True, seconds=3)
    assert result["checks"] == [] and result["minimum"] == 2
    assert check_graph(p, result["edges"]) == 2


def test_no_candidate_for_other_stages_or_expired_budget():
    assert candidate(Spec(55, 8, 2, 6), deadline=0.0) is None
    assert candidate(Spec(55, 8)) is None
    assert candidate(Spec(55, 8, 2, 6, 2, 1)) is None
    assert candidate(Spec(55, 8, 3, 6)) is None
