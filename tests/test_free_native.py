"""Сверка построений и двух реализаций проверки свидетельства."""

import networkx as nx
import pytest

from engine import free_witness
from engine.free_model import Spec
from engine.free_pairs import dense_edges


def _check(p, edges, d):
    assert nx.diameter(nx.Graph(edges)) == d
    assert free_witness._python_diameter(p, edges) == d
    if free_witness._native_diameter is not None:
        assert free_witness._native_diameter(p.n, p.k, p.w, p.l, p.c, p.m, edges) == d


@pytest.mark.parametrize("n", [63, 64, 65, 127, 128, 129])
def test_word_boundaries(n):
    # Две одинаковые копии с началом очередной строки не на границе слова.
    edges = [(i * n + x, i * n + (x + j) % n) for i in range(2) for x in range(n) for j in (1, 2)]
    edges += [(x, n + x) for x in range(n)]
    _check(Spec(n, 4, 2, 1), edges, (n // 2 + 1) // 2 + 1)


@pytest.mark.parametrize(
    "n,k",
    [(4, 3), (5, 4), (6, 3), (7, 4), (8, 4), (9, 4), (9, 6), (10, 7), (13, 6), (15, 8), (16, 8), (20, 13)],
)
def test_dense_construction(n, k):
    for w, c in ((2, 1), (3, 2), (3, 3), (4, 3), (3, 4)):
        for extra in (0, 1, 2, 3):
            l = w - 1 + extra
            m = w * (c - 1) + extra if c > 1 else 0
            if (n * w * l) % 2 or (n * w * c * m) % 2:
                continue
            p = Spec(n, k, w, l, c, m)
            _check(p, dense_edges(p), 1 if p.degree == p.size - 1 else 2)


def test_odd_dense_block_has_direct_witness():
    from engine.free_minimum import minimize

    p = Spec(15, 8, 4, 6, 2, 5)
    result = minimize(p, seconds=2, edges=True)
    assert result["checks"] == [] and result["minimum"] == 2
    _check(p, result["edges"], 2)


@pytest.mark.parametrize("bad", [(True, 2), (1 << 512, 2), (-1, 0), (0, 8), (1, 1), (2,), [1, 0], None])
def test_native_rejects_bad_edges(bad):
    p = Spec(4, 3, 2, 1)
    edges = dense_edges(p)
    edges[0] = (0, 1)
    edges[-1] = bad
    if free_witness._native_diameter is not None:
        assert free_witness._native_diameter(4, 3, 2, 1, 1, 0, edges) == 0
    with pytest.raises(ValueError):
        free_witness.check_graph(p, edges)


def test_native_rejects_wrong_layer_quota(monkeypatch):
    edges = dense_edges(Spec(8, 4, 2, 2))
    if free_witness._native_diameter is not None:
        assert free_witness._native_diameter(8, 5, 2, 1, 1, 0, edges) == 0
    monkeypatch.setattr(free_witness, "_native_diameter", None)
    assert free_witness.check_graph(Spec(8, 4, 2, 2), edges) == 2


def test_direct_bounds(monkeypatch):
    from engine.free_block import recursive_edges
    from research.benchmark_free import grid

    for rows in grid()[1:]:
        for params in rows[::223]:
            p = Spec(*params)
            direct = free_witness.direct_diameter
            first, second = direct(p), direct(p, recursive=True)
            with monkeypatch.context() as patch:
                patch.setattr(free_witness, "_native_construction", None)
                assert first == direct(p)
                assert second == direct(p, recursive=True)
            graph = recursive_edges(p)
            assert second == free_witness._python_diameter(p, graph)
            if second >= 3 and p.size < 60:
                assert nx.diameter(nx.Graph(graph)) == second


@pytest.mark.parametrize(
    "n,k,w,l", [(4, 3, 5, 1), (4, 3, 6, 2), (4, 3, 8, 1), (5, 4, 6, 1), (10, 8, 3, 1), (9, 4, 3, 2)]
)
def test_covering_shifts(n, k, w, l):
    from math import isqrt

    from engine.free_block import recursive_edges

    size = n * w
    d = min(isqrt(size), n if k == n - 1 else k // 2 + 1)
    q = d - 1 + size // d
    for c in (2, 3, 4):
        for extra in range(c - 1):
            m = (c - 1) * q + extra
            if size * c * m % 2:
                continue
            p = Spec(n, k, w, l, c, m)
            _check(p, recursive_edges(p, covering=True), 2)
