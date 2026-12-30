"""Малые радиусы, граница двух машинных слов и точный диаметр."""

from itertools import product
from math import prod
from random import Random

import networkx as nx
import pytest

from engine import free_minimum as fm
from engine import free_witness, rules


def test_short_segments():
    # Перебираем слова из внутренних (0) и внешних (1) шагов.
    for n, k in ((4, 3), (12, 4), (32, 3)):
        for w, l, cap, t in product((2, 3, 5), (1, 2, 4), (1, 2, n - 1), range(1, 4)):
            total = 0
            for length in range(1, t + 1):
                for steps in product((0, 1), repeat=length):
                    if not sum(steps) or (w == 2 and sum(steps) % 2 == 0):
                        continue
                    sections = "".join(map(str, steps)).split("1")
                    if max(map(len, sections)) > cap:
                        continue
                    options = prod(min(n - 1, k * (k - 1) ** (len(s) - 1)) for s in sections if s)
                    for i, step in enumerate(steps):
                        if step:
                            options *= l - (i > 0 and steps[i - 1] == 1)
                    total += options
            assert rules.segment_bound(n, k, w, l, cap, t) == total


@pytest.mark.parametrize(
    "values, expected",
    [
        ((24, 3, 2, 1), 3),
        ((8, 3, 6, 1), 4),
        ((12, 4, 4, 2, 3, 1), 3),
        ((16, 3, 2, 1, 3, 1), 4),
    ],
)
def test_route_bound(values, expected):
    assert fm._route_bound(fm.Spec(*values)) == expected


@pytest.mark.skipif(free_witness._native_diameter is None, reason="Нет модуля C++")
def test_two_word_bfs():
    rng = Random(774)
    for n in range(65, 129):
        # Применяем допустимые перестановки концов двух хорд. Цикл фиксирован.
        shifts = rng.sample(range(2, (n + 1) // 2), 1 + n % 6)
        chords = {(min(u, (u + d) % n), max(u, (u + d) % n)) for d in shifts for u in range(n)}
        for _ in range(5):
            (a, b), (c, d) = rng.sample(sorted(chords), 2)
            pair = {tuple(sorted(edge)) for edge in ((a, d), (b, c))}
            if pair.isdisjoint(chords) and all(1 < v - u < n - 1 for u, v in pair):
                chords -= {(a, b), (c, d)}
                chords.update(pair)
        edges = [(i, (i + 1) % n) for i in range(n)] + list(chords)
        k = 2 * len(shifts) + 2
        expected = nx.diameter(nx.Graph(edges))
        assert free_witness._native_diameter(n, k, 1, 0, 1, 0, edges) == expected
        assert free_witness._python_diameter(fm.Spec(n, k), edges) == expected

    # Три попарно изолированные компоненты из двух слоёв.
    edges = [(i + u, i + (u + d) % 16) for i in range(0, 96, 16) for u in range(16) for d in (1, 2)]
    edges += [(i + u, i + u + 16) for i in range(0, 96, 32) for u in range(16)]
    assert free_witness._native_diameter(16, 4, 6, 1, 1, 0, edges) == 0
