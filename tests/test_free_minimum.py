"""Сквозные проверки значения, границ и графа без доверия к сохранённому D."""

import csv
from pathlib import Path

import pytest

from engine import free_minimum as fm
from engine import free_sat
from engine.free_model import Spec
from engine.free_witness import check_graph

_RESEARCH = Path(__file__).resolve().parents[1] / "research"


@pytest.mark.parametrize(
    "filename,fields,column,count",
    [("inputs/atlas.csv", "nkwl", "D", 357), ("results/blocks.csv", "nkwlcm", "D3", 2074)],
)
def test_regression_tables(filename, fields, column, count):
    # Сравнение со старым числом происходит только после завершения поиска.
    # Не требуется и не предполагается эквивалентность двух постановок в общем случае.
    with (_RESEARCH / filename).open(encoding="utf-8", newline="") as src:
        data = list(csv.DictReader(src))
    assert len(data) == count
    for row in data:
        p = Spec(*(int(row[key]) for key in fields))
        answer = fm.minimize(p, seconds=5, edges=p.stage < 3)
        assert answer["scope"] == "free" and answer["proved"], (p, answer)
        assert answer["lb"] == answer["minimum"] == answer["ub"] == int(row[column]), p
        if p.stage < 3:
            assert check_graph(p, answer["edges"]) == answer["minimum"]


def test_route_bound_uses_every_level():
    p = Spec(6, 3, 3, 1, 4, 1)
    assert fm.rules.moore(p.size, p.degree) == 3
    assert fm._route_bound(p) == 4
    assert fm.minimize(p, seconds=0)["lb"] >= 4


@pytest.mark.parametrize("p", [Spec(6, 4, 4, 2), Spec(24, 23, 5, 3), Spec(60, 59, 6, 4)])
def test_saturation_of_mutual_omissions(p):
    deficit = p.w - 1 - p.l
    assert p.n * deficit**2 == (p.w - 1) * p.l * (p.l - 1)
    assert fm.minimize(p, seconds=0)["lb"] == 3
    assert fm.minimize(p, seconds=2)["minimum"] == 3


def test_same_number_of_edges_changes_diameter():
    for l, m, expected in ((3, 7, 3), (4, 6, 2)):
        p = Spec(128, 33, 3, l, 2, m)
        result = fm.minimize(p, seconds=3, edges=True)
        assert result["checks"] == []
        assert len(result["edges"]) == 16512
        assert result["minimum"] == check_graph(p, result["edges"]) == expected


def test_block_sat_and_exclusion_with_no_heuristics(monkeypatch):
    # Искусственно оставляем более широкий обоснованный интервал,
    # чтобы этот тест действительно проходил через SAT и проверку рёбер.
    p = Spec(4, 3, 3, 1, 2, 1)
    monkeypatch.setattr(fm, "bounds", lambda spec: [fm.Bound(2, 4, "test")])
    monkeypatch.setattr(fm, "_candidates", lambda *_: iter(()))
    result = fm.minimize(p, seconds=4, edges=True)
    assert result["minimum"] == check_graph(p, result["edges"]) == 3
    assert [(t["target"], t["status"]) for t in result["checks"]] == [(3, "SAT"), (2, "UNSAT")]


def test_undecided_is_not_an_optimum(monkeypatch):
    p = Spec(14, 13, 3, 1, 2, 4)
    monkeypatch.setattr(fm, "_threshold", lambda *_: ("UNKNOWN", None, "Лимит"))
    answer = fm.minimize(p, edges=True)
    assert answer["lb"] == 2 and answer["ub"] == 3
    assert answer["stop"] == "Лимит" and not answer["proved"]
    assert answer["minimum"] is None
    assert check_graph(p, answer["edges"]) == answer["witness_diameter"] == 3


def test_exact_without_witness_and_no_budget():
    answer = fm.minimize(Spec(288, 73, 3, 4, 2, 6), seconds=0, edges=True)
    assert answer["minimum"] == 2 and answer["proved"]
    assert not answer["checks"] and answer["edges"] is answer["witness_diameter"] is None


def test_model_limit_falls_back_to_full_search(monkeypatch):
    p = Spec(4, 3, 2, 1, 2, 1)
    monkeypatch.setattr(free_sat, "decide", lambda *_: ("UNKNOWN", None, "Лимит"))
    status, graph, detail = fm._threshold(p, 2, None)
    assert status == "SAT" and check_graph(p, graph) == 2
    assert "Лимит" in detail


def test_no_false_success_after_bad_sat_response(monkeypatch):
    monkeypatch.setattr(fm, "_candidates", lambda *_: iter(()))
    monkeypatch.setattr(fm, "_threshold", lambda *_: ("SAT", [], "ошибка"))
    with pytest.raises(ValueError):
        fm.minimize(Spec(14, 13, 3, 1, 2, 4))


@pytest.mark.parametrize("seconds", [-1, True, float("inf"), float("nan")])
def test_bad_limit(seconds):
    with pytest.raises(ValueError):
        fm.minimize(Spec(6, 3), seconds=seconds)


@pytest.mark.parametrize(
    "params",
    [
        (3, 2),
        (5, 3),
        (6, 3, 1, 0, 2, 1),
        (5, 4, 3, 1),
        (5, 4, 3, 2, 3, 1),
        (6, 4, 2, 7),
        (6, 4, 2, 1, 2, 13),
        (True, 3),
        (6, 3, 2, 1, 2, 1.0),
    ],
)
def test_bad_params(params):
    with pytest.raises(ValueError):
        Spec(*params)


def test_lift_to_more_than_two_cylinders():
    for c in (3, 4, 5):
        for n, w, quota in ((9, 2, 2), (16, 3, 5)):
            p = Spec(n, n - 1, w, 1, c, quota * (c - 1))
            answer = fm.minimize(p, seconds=0)
            assert answer["minimum"] == 2
            # Независимо проверим существование, повторив парную конструкцию.
            pair = Spec(n, n - 1, w, 1, 2, quota)
            edges = fm.minimize(pair, edges=True, seconds=2)["edges"]
            span = n * w
            base = [(i, j) for i, j in edges if max(i, j) < span]
            across = [(i, j - span) for i, j in edges if i < span <= j]
            graph = [(u + span * t, v + span * t) for t in range(c) for u, v in base]
            graph.extend(
                (u + span * t, v + span * h) for h in range(c) for t in range(h) for u, v in across
            )
            assert check_graph(p, graph) == 2
