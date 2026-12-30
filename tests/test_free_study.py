"""Аудит выдачи трёх уровней и независимой проверки вложенных графов."""

import json
import sys

import networkx as nx
import pytest

from engine import __main__
from engine.free_model import Spec
from engine.free_study import solve, study, verify_prefixes


def test_study_edges(monkeypatch, capsys):
    argv = "gre study --n 12 --k 5 --w 3 --l 2 --c 2 --m 3 --edges --sequential".split()
    monkeypatch.setattr(sys, "argv", argv)
    __main__.main()
    data = json.loads(capsys.readouterr().out)
    assert data["joint"] == "proved"
    assert [r["minimum"] for r in data["sequential"]] == [2, 3, 2]
    stages = data["stages"]
    assert [r["minimum"] for r in stages] == [2, 3, 2]
    assert [r["edge_count"] for r in stages] == [30, 126, 360]
    block = nx.Graph(stages[-1]["edges"])
    for row in stages:
        assert row["elapsed_seconds"] >= 0
        assert row["verification"] == "verified" and not row["threshold_search"]
        assert nx.diameter(block.subgraph(range(row["vertex_count"]))) == row["minimum"]
    assert any("4.11" in text for text in stages[-1]["references"])


def test_wrong_diameter_fails():
    p = Spec(4, 3)
    with pytest.raises(RuntimeError):
        verify_prefixes(p, list(nx.complete_graph(4).edges), 2)


def test_independent_minima_need_not_certify_joint_attainment():
    data = study(Spec(12, 5, 3, 2, 2, 3), seconds=0)
    assert all(r["proved"] and "edges" not in r for r in data["stages"])
    assert data["joint"] == "unknown"


def test_open_does_not_claim_success():
    row = solve(Spec(14, 13, 3, 1, 2, 4), 0, False)
    assert not row["proved"] and row["minimum"] is None
    assert (row["lb"], row["ub"]) == (2, 3)


def test_nonoptimal_wheel_is_not_rejected():
    row = solve(Spec(8, 3, 2, 2), 5, True)
    assert row["basis_diameters"] == [3, 2]
    assert row["proved"] and row["scope"] == "free"
