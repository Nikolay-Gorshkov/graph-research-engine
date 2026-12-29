"""Проверка минимума на независимых аффинных картах для разных рёбер."""

from itertools import combinations, product
from random import Random

import pytest

from research import check_vertical as vertical


@pytest.mark.parametrize("q", [3, 4, 5, 7, 8, 9])
def test_attained(q):
    result = vertical.check(q)
    assert result["improved" if q == 3 else "mixed"][3] == vertical.affine_minimum(q)


@pytest.mark.parametrize("q", [3, 5, 7])
def test_independent_affine_maps(q):
    """Поля простого порядка. Обратная карта задаётся симметрией рёбер."""
    rng = Random(8601 + q)
    m = q * q
    points = list(product(range(q), repeat=2))
    graph = [set() for _ in range(12 * m)]

    def join(rows, u, v):
        rows[u].add(v)
        rows[v].add(u)

    # В каждом слое подряд A, C, B. Кольцевая нумерация не используется.
    for i in range(4):
        base = 3 * m * i
        for s, u, v in product(range(q), repeat=3):
            point = base + m + q * u + v
            join(graph, point, base + q * s + (v - s * u) % q)
            join(graph, point, base + 2 * m + q * s + (u - s * v) % q)
            join(graph, base + q * s + u, base + 2 * m + q * pow(s, q - 2, q) + v)

    for _ in range(12):
        rows = [row.copy() for row in graph]
        for i, j in combinations(range(4), 2):
            while True:
                a, b, c, d, e, f = (rng.randrange(q) for _ in range(6))
                if (a * d - b * c) % q:
                    break
            offset = ((i ^ j) - 1) * m
            for x, y in points:
                u, v = (a * x + b * y + e) % q, (c * x + d * y + f) % q
                join(rows, 3 * i * m + offset + q * x + y, 3 * j * m + offset + q * u + v)
        closed = [row | {i} for i, row in enumerate(rows)]
        masks = [sum(1 << x for x in row) for row in closed]
        for _ in range(2):
            expanded = []
            for row in closed:
                seen = 0
                for x in row:
                    seen |= masks[x]
                expanded.append(seen)
            masks = expanded
        far = sum(len(rows) - mask.bit_count() for mask in masks)
        assert far >= 2 * vertical.affine_minimum(q)
