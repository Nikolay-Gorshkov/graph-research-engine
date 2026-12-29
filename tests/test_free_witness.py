"""Полные свидетельства с нумерацией по цилиндру, слою и позиции."""

import json
from itertools import combinations

import pytest

from engine.free_model import Spec
from engine.free_witness import check_graph

K4 = list(combinations(range(4), 2))
CUBE = [(i, (i + 1) % 8) for i in range(8)] + [(i, (i + 3) % 8) for i in range(0, 8, 2)]


def _copies(edges, order, count):
    return [(u + i * order, v + i * order) for i in range(count) for u, v in edges]


def _prism(edges, order):
    return _copies(edges, order, 2) + [(u, u + order) for u in range(order)]


def test_three_stages_and_json_pairs():
    cylinder = _prism(K4, 4)
    block = _prism(cylinder, 8)
    assert check_graph(Spec(4, 3), K4) == 1
    assert check_graph(Spec(4, 3, 2, 1), cylinder) == 2
    pairs = json.loads(json.dumps([(v, u) for u, v in reversed(block)]))
    assert check_graph(Spec(4, 3, 2, 1, 2, 1), pairs) == 3
    assert check_graph(Spec(4, 3, 2, 4, 2, 8), list(combinations(range(16), 2))) == 1


def test_nonoptimal_ancestors_are_allowed():
    # Куб имеет диаметр 3, хотя на том же цикле с антиподами диаметр 2.
    # Тождественные паросочетания добавляют по единице к обоим диаметрам.
    other = CUBE[:8] + [(i, i + 4) for i in range(4)]
    assert check_graph(Spec(8, 3), other) == 2
    assert check_graph(Spec(8, 3), CUBE) == 3
    assert check_graph(Spec(8, 3, 2, 1), _prism(other, 8)) == 3
    cylinder = _prism(CUBE, 8)
    assert check_graph(Spec(8, 3, 2, 1), cylinder) == 4
    assert check_graph(Spec(8, 3, 2, 1, 2, 1), _prism(cylinder, 16)) == 5


def test_farthest_pair_does_not_contain_zero():
    prism = [(i, (i + 1) % 6) for i in range(6)] + [(0, 2), (1, 4), (3, 5)]
    edges = _copies(prism, 6, 2) + [(i, 6 + j) for i, j in enumerate((0, 1, 3, 5, 2, 4))]
    assert check_graph(Spec(6, 3, 2, 1), edges) == 3


def test_quota_is_total_over_other_layers():
    links = [(0, 4), (1, 5), (2, 8), (3, 9), (6, 10), (7, 11)]
    assert check_graph(Spec(4, 3, 3, 1), _copies(K4, 4, 3) + links) == 3


@pytest.mark.parametrize(
    "edge",
    [None, "01", (), (0,), (0, 1, 2), (False, 1), (0, 1.0), (-1, 1), (0, 4), (1, 1), (0, 2), (2, 0)],
)
def test_bad_edge_even_if_total_count_is_correct(edge):
    with pytest.raises(ValueError):
        check_graph(Spec(4, 3), [edge, *K4[1:]])


def test_missing_edges_and_wrong_cycle():
    with pytest.raises(ValueError):
        check_graph(Spec(4, 3), K4[:-1])
    perm = (1, 0, 2, 3, 4, 5)
    with pytest.raises(ValueError, match="цикла"):
        check_graph(Spec(6, 3), [(perm[u], perm[v]) for u in (0, 2, 4) for v in (1, 3, 5)])


def test_wheels_must_agree_at_each_position():
    rotated = [((u + 1) % 8 + 8, (v + 1) % 8 + 8) for u, v in CUBE]
    with pytest.raises(ValueError, match="Колесо"):
        check_graph(Spec(8, 3, 2, 1), CUBE + rotated + [(i, i + 8) for i in range(8)])


def test_cylinder_matchings_must_also_agree():
    block = _prism(_prism(K4, 4), 8)
    block.remove((8, 12))
    block.remove((9, 13))
    with pytest.raises(ValueError, match="Цилиндр"):
        check_graph(Spec(4, 3, 2, 1, 2, 1), block + [(8, 13), (9, 12)])


def test_equal_total_degrees_are_not_enough():
    block = _prism(_prism(K4, 4), 8)
    block.remove((0, 4))
    block.remove((8, 12))
    with pytest.raises(ValueError, match="квоты"):
        check_graph(Spec(4, 3, 2, 1, 2, 1), block + [(0, 12), (4, 8)])


def test_disconnected_cylinders_even_if_block_is_connected():
    broken = _copies(_prism(K4, 4), 8, 2)
    with pytest.raises(ValueError, match="не связен"):
        check_graph(Spec(4, 3, 4, 1), broken)
    # Перекрёстные связи соединяют обе компоненты через другую копию.
    block = _prism(broken, 16)
    block.remove((0, 16))
    block.remove((8, 24))
    with pytest.raises(ValueError, match="Цилиндр не связен"):
        check_graph(Spec(4, 3, 4, 1, 2, 1), block + [(0, 24), (8, 16)])


def test_disconnected_block_with_connected_cylinders():
    pair = _prism(_prism(K4, 4), 8)
    with pytest.raises(ValueError, match="не связен"):
        check_graph(Spec(4, 3, 2, 1, 4, 1), _copies(pair, 16, 2))
