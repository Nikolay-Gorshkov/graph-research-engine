"""Проверки условий трёх этапов на небольших размеченных графах."""

import json
from itertools import combinations

import pytest

from research.qa.graphqa.structure import check_graph
from research.qa.graphqa.validate import audit


def copies(parent, size):
    """Соединяет две копии по одинаковым локальным номерам.

    @param parent Рёбра копируемого графа.
    @param size Число вершин графа.
    """
    edges = [(i + offset, j + offset) for offset in (0, size) for i, j in parent]
    return edges + [(i, size + i) for i in range(size)]


@pytest.mark.parametrize("n", (3, 4, 6))
def test_cycle_without_chords_is_not_a_wheel(n):
    """Проверяет обязательное наличие хорды у каждой вершины колеса.

    @param n Число вершин в колесе.
    """
    ring = [(i, (i + 1) % n) for i in range(n)]
    with pytest.raises(ValueError, match="N ≥ 4"):
        check_graph({"N": n, "K": 2}, ring)


def test_rejects_different_wheel_even_when_degrees_match():
    """Выявляет смешение оснований с одинаковой последовательностью степеней."""
    cycle = [(i, (i + 1) % 6) for i in range(6)]
    first = cycle + [(0, 2), (1, 4), (3, 5)]
    second = cycle + [(0, 3), (1, 4), (2, 5)]
    graph = first + [(i + 6, j + 6) for i, j in second] + [(i, i + 6) for i in range(6)]
    with pytest.raises(ValueError, match="копия"):
        check_graph({"N": 6, "K": 3, "W": 2, "L": 1}, graph, parent=first)


def test_block_requires_same_labelled_cylinder(tmp_path):
    """Выявляет перестановку межслойных рёбер только во втором цилиндре.

    @param tmp_path Временный каталог теста.
    """
    wheel = list(combinations(range(4), 2))
    cylinder = copies(wheel, 4)
    record = dict(N=4, K=3, W=2, L=1, C=2, M=1, parent_edges=cylinder, edges=copies(cylinder, 8))
    path = tmp_path / "block.json"
    path.write_text(json.dumps(record))
    checked = audit(path)
    assert checked["parent_checked"] and checked["result"]["score"][0] == 3
    record["edges"][28:30] = [(8, 13), (9, 12)]
    path.write_text(json.dumps(record))
    invalid = audit(path)
    assert invalid["violations"] and invalid["result"] is None
    assert "копия" in invalid["violations"][0]["evidence"]


def test_rejects_duplicate_json_key(tmp_path):
    """Проверяет отклонение неоднозначного описания параметров.

    @param tmp_path Временный каталог теста.
    """
    path = tmp_path / "ambiguous.json"
    path.write_text('{"N":4,"N":5}')
    assert "повторяется" in audit(path)["violations"][0]["evidence"]
