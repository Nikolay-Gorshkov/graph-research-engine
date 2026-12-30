"""Прямое построение по §4.5 и независимая проверка рёбер всего блока."""

import pytest

from engine.free_model import Spec
from engine.free_switch import switch_edges
from engine.free_witness import check_graph


def test_small_switch_example():
    p = Spec(8, 4, 2, 4, 2, 1)
    edges = switch_edges(p)
    assert edges == switch_edges(p)
    assert check_graph(p, edges) == 2
    assert len(edges) == 144
    # В каждом колесе порядок 00,10,01,11,31,21,30,20.
    # Две замены добавляют четыре ребра 13 между колёсами.
    for x, y in ((1, 12), (3, 14), (4, 9), (6, 11)):
        assert (x, y) in edges
    for x, y in ((1, 11), (3, 9), (4, 14), (6, 12)):
        assert (x, y) not in edges


def test_switch_family_through_256_vertices():
    # Параметры перечислены непосредственно по теореме, без вызова
    # распознавателя _switch. В том числе b>h/4 и случаи без замен.
    count = 0
    for s in range(2, 17):
        for u in range(1, 16 // s + 1):
            h = s * u
            for a in range(1, s + 1):
                if s * (a - 1) % 2:
                    continue
                for b in range((h - a) // 2 + 1):
                    if b and u % 2 and (s % 2 or 2 * a > s):
                        continue
                    p = Spec(4 * s, 2 * s + a - 1, 2 * u, 4 * h - 2 * s + b, 2, 1)
                    edges = switch_edges(p)
                    assert edges is not None, p
                    assert check_graph(p, edges) == 2, p
                    # В каждом колесе классы 01 занимают первую половину
                    # цикла. Конечный разрез обязан достигнуть границы.
                    cut = sum((x % p.n < 2 * s) != (y % p.n < 2 * s) for x, y in edges if y < 8 * h)
                    assert cut == 4 * h * h, p
                    count += 1
    assert count == 496


@pytest.mark.parametrize(
    "p",
    [
        Spec(8, 4),
        Spec(8, 4, 2, 4),
        Spec(8, 4, 2, 4, 3, 1),
        Spec(8, 4, 2, 3, 2, 1),
        Spec(8, 4, 2, 5, 2, 1),
        Spec(12, 6, 6, 31, 2, 1),
        Spec(12, 7, 4, 18, 2, 1),
    ],
)
def test_switch_not_applicable(p):
    assert switch_edges(p) is None


@pytest.mark.parametrize(
    "p",
    [
        Spec(68, 34, 2, 34, 2, 1),
        Spec(32, 16, 6, 80, 2, 1),
        Spec(8, 4, 2, 4, 2, 2),
        Spec(8, 4, 2, 4, 3, 3),
        Spec(8, 4, 2, 4, 5, 63),
        Spec(16, 8, 6, 45, 3, 5),
    ],
)
def test_switch_sizes_and_quota_remainders(p):
    assert check_graph(p, switch_edges(p)) == 2
