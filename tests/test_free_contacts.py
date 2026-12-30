"""Группы контактов, перенос схемы распределения концов и полный малый контроль."""

from math import factorial

import networkx as nx
import pytest

from engine import free_direct, free_minimum, free_witness
from engine.free_model import Spec
from research.check_v13_small import counts, verify


def test_small_histograms_include_nonoptimal_bases():
    # Каждое из трёх колёс делим на две пары, затем выбираем биекции между парами.
    assert counts((4, 3, 3, 1)) == {(1, 3): 6**3 * 2**3}
    assert counts((8, 3, 2, 8, 2, 16)) == {(2, 2, 2): 13, (3, 2, 2): 18}
    result = verify((6, 3, 2, 1, 2, 12))
    assert result["graphs"] == 4 * factorial(6)
    assert result["simultaneous"] == 108
    assert result["free"] == result["sequential"] == (2, 2, 2)


@pytest.mark.parametrize(
    "values,exclude",
    [
        ((4, 3, 2, 3, 6, 1), True),  # слишком мал размер
        ((4, 3, 3, 1, 5, 1), True),  # недостаточна степень
        ((5, 4, 2, 1, 5, 1), True),  # в равенстве нужен размер 8
        ((4, 3, 2, 2, 5, 1), True),  # только остаток по модулю 3
        ((5, 4, 2, 3, 6, 1), False),
        ((6, 5, 2, 4, 7, 1), False),
        ((4, 3, 2, 4, 7, 1), False),  # цилиндр полон
        ((4, 3, 2, 1, 3, 1), False),
        ((4, 3, 2, 2, 5, 2), False),
    ],
)
def test_contact_conditions(values, exclude):
    p = Spec(*values)
    assert free_minimum._contacts_exclude_three(p) is exclude
    if exclude:
        assert free_minimum.minimize(p, seconds=0)["lb"] >= 4


@pytest.mark.parametrize(
    "values,d",
    [
        ((4, 3, 2, 2, 5, 1), 4),
        ((4, 3, 2, 1, 6, 1), 4),
        ((4, 3, 2, 1, 7, 1), 4),
        ((4, 3, 2, 2, 8, 1), 4),
        ((8, 3, 2, 3, 4, 2), 3),
    ],
)
def test_exact_without_search(values, d):
    p = Spec(*values)
    assert free_minimum.minimize(p, seconds=0)["minimum"] == d
    result = free_minimum.minimize(p, seconds=5, edges=True)
    assert not result["checks"]
    assert nx.diameter(nx.Graph(result["edges"])) == result["minimum"] == d


def test_periodic_directions():
    # В том числе нечётная ширина, противоположная копия, неполный период
    # и число копий больше числа вершин основания.
    for n, k, w, l in [(4, 3, 2, 1), (5, 4, 3, 2), (7, 4, 2, 5), (10, 3, 2, 3)]:
        for c in range(3, 128 // (n * w) + 1):
            for m in range(1, c - 1):
                if n * w * c * m % 2:
                    continue
                p = Spec(n, k, w, l, c, m)
                for rule in free_direct.PORTS:
                    graph = rule.builder(p)
                    d = free_witness._python_diameter(p, graph) if graph is not None else 0
                    assert rule.diameter(p) == d
                    if d and free_minimum._contacts_exclude_three(p):
                        assert d >= 4
