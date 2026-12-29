"""Оставшиеся 53 порога из прогона 7876c1d. Входы не содержат ответов."""

import json
import os
import subprocess
from pathlib import Path

import networkx as nx
import pytest

from engine.free_minimum import minimize
from engine.free_model import Spec
from research.negative_free import verify
from tests import test_free_six as six
from tests import test_free_sixteen as sixteen
from tests.test_free_independent import _independent

RESEARCH = Path(__file__).resolve().parents[1] / "research"
CASES = [json.loads(row) for row in (RESEARCH / "inputs/threshold53.jsonl").read_text().splitlines()]


def _replay_five(tmp_path):
    # Две независимые реализации, не используют GRE, общих таблиц нет.
    for name in ("check_repeats", "check_deficit"):
        binary = tmp_path / name
        subprocess.run(
            [os.environ.get("CXX", "c++"), "-std=c++17", "-O3", RESEARCH / f"{name}.cpp", "-o", binary],
            check=True,
        )
        subprocess.run([binary], check=True)


@pytest.mark.parametrize("case", CASES, ids=lambda x: "-".join(map(str, x["params"])))
def test_threshold(case, tmp_path):
    assert len({tuple(row["params"]) for row in CASES}) == len(CASES) == 53
    params, threshold = tuple(case["params"]), case["threshold"]
    p = Spec(*params)
    answer = minimize(p, seconds=5, edges=True)
    d = answer["minimum"]
    assert answer["proved"] and answer["lb"] == d == answer["ub"] == answer["witness_diameter"]
    assert d in (threshold, threshold + 1)

    # Допустимость и достижимость подтверждаем моделью без отсечений GRE.
    # Граф задан полностью. Фиксация нужна только для верхней границы.
    edges = answer["edges"]
    found = _independent(params, d, fixed=edges)
    assert found is not None
    assert len(edges) == found.size() == p.size * p.degree // 2
    assert nx.utils.graphs_equal(found, nx.Graph(edges))
    assert nx.diameter(found) == d

    # Для нижней границы нельзя фиксировать ни одного ребра сверх цикла.
    if d == 2:
        assert p.degree < p.size - 1
    elif params == (6, 3, 5, 3):
        assert d == 3
        _replay_five(tmp_path)
    elif params == (6, 3, 3, 1, 2, 3):
        assert d == 3
        six.test_all_placements([(0, 3), (1, 4), (2, 5)], 10)
        six.test_all_placements([(0, 2), (1, 4), (3, 5)], 60)
    elif params == (16, 3, 2, 3):
        assert d == 3
        sixteen.test_all_labelled_wheels()
        sixteen.test_local_matchings()
    else:
        assert verify(params, d - 1)
