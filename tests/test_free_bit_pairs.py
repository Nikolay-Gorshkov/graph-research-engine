"""Проверки конструкции §4.7 без использования таблиц диаметров."""

from itertools import combinations

import pytest

from engine.free_bit_pairs import _second, edges
from engine.free_minimum import Spec, minimize
from engine.free_witness import _python_diameter


def test_two_colors_have_both_intermediate_types():
    for w in range(2, 20):
        for c in range(1, 9):
            count = w * c
            if count < 5:
                continue
            rows = [0] * count
            for i, j in combinations(range(count), 2):
                if _second(w, c, i, j):
                    rows[i] |= 1 << j
                    rows[j] |= 1 << i
            for i, j in combinations(range(count), 2):
                others = ((1 << count) - 1) ^ (1 << i) ^ (1 << j)
                assert (rows[i] ^ rows[j]) & others not in (0, others)


@pytest.mark.parametrize("w,c", [(2, 3), (2, 4), (3, 2), (3, 3), (4, 2), (5, 1), (6, 1), (7, 1), (6, 2)])
@pytest.mark.parametrize("h", [3, 4, 5])
def test_bit_matching_and_completion(h, w, c):
    n, k = 4 * h, 2 * h - 1
    for count, extra in [(1, 0), (1, 1), (2, 0), (n - 1, 1), (n, 0)]:
        l = count * (w - 1) + min(w - 2, extra)
        m = count * w * (c - 1) + (extra if c > 1 else 0)
        p = Spec(n, k, w, l, c, m)
        graph = edges(p)
        assert _python_diameter(p, graph) == 2
        assert _python_diameter(Spec(n, k), [(u, v) for u, v in graph if v < n]) == 2
        assert minimize(p, seconds=0)["minimum"] == 2


def test_diameter_can_drop_between_stages():
    p = Spec(12, 5, 3, 2, 2, 3)
    result = minimize(p, edges=True)
    cylinder = Spec(12, 5, 3, 2)
    assert result["checks"] == [] and result["minimum"] == 2
    assert _python_diameter(cylinder, [(u, v) for u, v in result["edges"] if v < 36]) == 3
    assert edges(cylinder) is None and minimize(cylinder, seconds=0)["minimum"] == 3
    assert edges(Spec(12, 5, 2, 1, 2, 2)) is None
