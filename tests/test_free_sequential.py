"""Сверка условной оптимизации с полными каталогами малых оснований."""

from copy import deepcopy

import pytest

from engine import free_sequential as seq
from engine.free_fallback import _graphs
from engine.free_minimum import minimize
from engine.free_model import Spec
from engine.free_witness import check_graph


def _specs(n=6, k=3, w=2, l=1, c=2, m=12):
    return [Spec(n, k), Spec(n, k, w, l), Spec(n, k, w, l, c, m)]


def _free(specs):
    return [minimize(p, seconds=0, edges=True) for p in specs]


def _prefixes(specs, graph):
    return [check_graph(p, [(u, v) for u, v in graph if max(u, v) < p.size]) for p in specs]


def test_study_example_includes_a_larger_intermediate_diameter():
    specs = _specs(12, 5, 3, 2, 2, 3)
    results = [minimize(p, seconds=2, edges=True) for p in specs]
    for p, r in zip(specs, results, strict=True):
        r["basis_diameters"] = _prefixes(specs[: p.stage], r["edges"])
    answer = seq.compare(specs, results, 0)
    assert answer["joint"] == "proved"
    assert [s["minimum"] for s in answer["stages"]] == [2, 3, 2]
    assert all(not s["checked"] and "edges" not in s for s in answer["stages"])


def test_compatible_block_supplies_all_three_witnesses_without_search(monkeypatch):
    specs = _specs()
    results = _free(specs)
    # Берём отдельную совместимую конструкцию, не требуя от трёх
    # независимых вызовов выбора одного и того же представителя.
    graph = next(e for e in _graphs(specs[2], None) if _prefixes(specs, e) == [2, 2, 2])
    results[2].update(edges=graph, basis_diameters=[2, 2, 2])
    original = deepcopy(results)
    monkeypatch.setattr(seq, "_candidates", lambda *_: pytest.fail("unnecessary enumeration"))
    answer = seq.compare(specs, results, 1, True)
    assert results == original
    assert answer["joint"] == "proved"
    for p, stage in zip(specs, answer["stages"], strict=True):
        assert stage["proved"] and not stage["checked"]
        assert stage["minimum"] == stage["lb"] == stage["ub"] == check_graph(p, stage["edges"]) == 2


def test_nonoptimal_parent_does_not_establish_or_disprove_compatibility():
    specs = _specs(8, 3, 2, 8, 2, 1)
    results = _free(specs)
    graph = next(g for g in _graphs(specs[1], None) if _prefixes(specs[:2], g) == [3, 2])
    results[1].update(edges=graph, basis_diameters=[3, 2])
    answer = seq.compare(specs, results, 0, True)
    # Плотность доказывает диаметр цилиндра, но данный граф непригоден.
    assert answer["stages"][1]["proved"]
    assert answer["stages"][1]["edges"] is None
    assert answer["joint"] == "unknown"
    answer = seq.compare(specs, results, 1, True)
    assert _prefixes(specs[:2], answer["stages"][1]["edges"]) == [2, 2]


def test_all_optimal_parents_appear():
    specs = _specs()
    # Три призмы и K_3,3 имеют диаметр два. На каждой призме ровно
    # 36 подходящих из 720 биекций, на K_3,3 их нет. Для M=12 все
    # межцилиндровые рёбра фиксированы. Сохраняются все 108 оснований.
    graphs = list(seq._candidates(specs, [2, 2], None))
    assert len({frozenset(g) for g in graphs}) == 108
    assert all(_prefixes(specs, g) == [2, 2, 2] for g in graphs)
    specs = _specs(8, 3, 2, 8, 2, 1)
    # Среди 31 колеса только 13 имеют минимальный диаметр два.
    assert len(list(seq._candidates(specs, [2], None))) == 13


def test_exhaustion_not_transferred_to_free_results():
    specs = _specs()
    results = _free(specs)
    # Имитируем только тривиальную нижнюю оценку для свободного цилиндра.
    results[1].update(lb=1, proved=False, minimum=None)
    original = deepcopy(results)
    answer = seq.compare(specs, results, 2, False)
    stage = answer["stages"][1]
    assert stage["minimum"] == 2 and stage["proved"] and stage["checked"] == 2880
    assert "edges" not in stage and results == original


@pytest.mark.parametrize("interrupt", [TimeoutError, MemoryError])
def test_interrupt_keeps_only_bounds(monkeypatch, interrupt):
    specs = _specs()
    results = _free(specs)

    def interrupted(*_):
        yield next(g for g in _graphs(specs[1], None) if check_graph(specs[1], g) == 3)
        raise interrupt

    monkeypatch.setattr(seq, "_candidates", interrupted)
    answer = seq.compare(specs, results, 5, False)
    stage = answer["stages"][1]
    assert stage["minimum"] is None and not stage["proved"] and stage["stop"]
    # Верхняя оценка свободного класса равна двум. Она не переносится.
    assert (stage["lb"], stage["ub"]) == (2, 3) and results[1]["ub"] == 2
    assert answer["joint"] == "unknown"


def test_invalid_prefix_diameter_rejected():
    specs = _specs(8, 3, 2, 8, 2, 1)
    results = _free(specs)
    graph = next(g for g in _graphs(specs[1], None) if _prefixes(specs[:2], g) == [3, 2])
    results[1].update(edges=graph, basis_diameters=[2, 2])
    with pytest.raises(RuntimeError, match="вложенного"):
        seq.compare(specs, results, 0, False)


@pytest.mark.parametrize("seconds", [None, -1, True, float("nan"), float("inf")])
def test_finite_separate_limits(seconds):
    specs = _specs()
    with pytest.raises(ValueError):
        seq.compare(specs, _free(specs), seconds)


def test_wrong_scope_and_parameters():
    specs = _specs()
    results = _free(specs)
    with pytest.raises(ValueError):
        seq.compare(specs, results[::-1], 0)
    results[0]["scope"] = "sequential"
    with pytest.raises(ValueError):
        seq.compare(specs, results, 0)
