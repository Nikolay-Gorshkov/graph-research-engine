"""Сверка прямых конструкций со структурой графа и независимым расчётом расстояний."""

from itertools import combinations
from random import Random

import pytest

from engine import free_double, free_minimum, free_orbits
from engine.free_excess import _matching_parity, exclusion
from engine.free_full import full_edges
from engine.free_model import Spec
from engine.free_witness import _python_diameter


@pytest.mark.parametrize(
    ("args", "diameter"),
    [
        ((16, 4), 3),
        ((30, 6), 2),
        ((4, 3, 7, 4), 2),
        ((4, 3, 8, 1), 4),
        ((5, 4, 10, 7), 2),
        ((6, 4, 13, 11), 2),
        ((8, 3, 9, 12), 2),
        ((4, 3, 2, 1, 8, 3), 3),
        ((4, 3, 3, 3, 2, 2), 2),
        ((4, 3, 3, 4, 3, 2), 2),
        ((4, 3, 4, 9, 2, 1), 2),
        ((10, 4, 3, 17, 2, 1), 2),
    ],
)
def test_direct_value_and_graph(monkeypatch, args, diameter):
    def forbidden(*args, **kwargs):
        pytest.fail("Прямая конструкция не должна запускать поиск")

    monkeypatch.setattr(free_minimum, "_threshold", forbidden)
    monkeypatch.setattr(free_minimum, "_candidates", forbidden)
    p = Spec(*args)
    result = free_minimum.minimize(p, seconds=0)
    assert result["proved"] and result["minimum"] == diameter
    assert not result["checks"]
    witness = free_minimum.minimize(p, edges=True)
    assert witness["proved"] and not witness["checks"]
    assert _python_diameter(p, witness["edges"]) == diameter


def test_saturation_parity_on_both_levels():
    for k in range(3, 14):
        assert _matching_parity(4 * k + 2, k, 2, 2) == bool(k % 2)
        assert not _matching_parity(4 * k + 4, k, 2, 2)
    for p in (Spec(22, 5, 2, 2), Spec(10, 4, 3, 3, 2, 2)):
        assert "чётной" in exclusion(p)
        assert free_minimum.minimize(p, seconds=0)["minimum"] == 3
    assert exclusion(Spec(10, 4, 3, 4, 2, 2)) is None


def test_orbit_and_halves_native_agree():
    native = pytest.importorskip("engine._native")
    rng = Random(87)
    for _ in range(240):
        n = rng.choice((4, 5, 6, 7, 8, 10, 12, 16, 24, 32, 64))
        w = rng.randint(2, 128 // n)
        c = rng.choice((1, rng.randint(1, 128 // (n * w))))
        k = rng.randint(3, n - 1)
        l = rng.randint(1, n * (w - 1))
        m = rng.randint(1, n * w * (c - 1)) if c > 1 else 0
        # Округление до допустимых чётностей.
        k += n * k % 2
        l += n * w * l % 2
        m += n * w * c * m % 2
        p = Spec(n, k, w, l, c, m)
        for kind, builder in ((6, free_orbits.edges), (7, free_double.halves)):
            graph = builder(p)
            wanted = _python_diameter(p, graph) if graph else 0
            assert native.free_construction(n, k, w, l, c, m, kind) == wanted, (p, kind)


@pytest.mark.parametrize("n", (4, 5, 8, 16, 17, 31, 32, 63, 64, 65))
def test_native_complete_layers(n):
    native = pytest.importorskip("engine._native")
    for l in {1, (n + 3) // 4, (n + 1) // 2, n}:
        for c, m in ((1, 0), (2, 1), (2, 2), (2, 3), (2, 2 * n)):
            p = Spec(n, n - 1, 2, l, c, m)
            d, graph = native.free_complete_layers(n, l, c, m)
            assert d == _python_diameter(p, graph)
            if c == 2:
                assert sorted(graph) == sorted(full_edges(p))


def test_invalid_native_hierarchy():
    native = pytest.importorskip("engine._native")
    graph = list(combinations(range(4), 2)) + list(combinations(range(4, 8), 2))
    graph.extend((i, i + 4) for i in range(4))
    assert native.free_diameter(4, 3, 1, 0, 2, 1, graph) == 0
    assert native.free_complete_layers(9, 10, 1, 0) is None
