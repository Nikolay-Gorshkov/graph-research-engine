"""Проверка всех трёх уровней одного и того же свидетеля приложения В."""

import pytest

from engine.free_block import block_bounds
from engine.free_joint import joint_edges
from engine.free_model import Spec
from engine.free_witness import _python_diameter, check_graph


@pytest.mark.parametrize(
    "p, diameters",
    [
        (Spec(6, 3, 3, 3, 3, 7), (2, 2, 2)),  # g=1, нечётные W, C и остатки
        (Spec(36, 8, 3, 7, 3, 19), (2, 2, 2)),  # g=3, нечётные W, C и остатки
        (Spec(36, 8, 3, 71, 3, 215), (2, 2, 2)),
        (Spec(36, 8, 3, 72, 3, 216), (2, 2, 2)),
        (Spec(96, 15, 2, 5, 2, 9), (2, 2, 2)),  # g=4
        (Spec(200, 24, 2, 5, 2, 10), (2, 2, 2)),  # g=5
        (Spec(64, 32, 3, 2, 3, 2), (2, 2, 3)),  # три нечётные части и дефицит
        (Spec(96, 48, 3, 1, 3, 4), (2, 3, 3)),
        (Spec(128, 33, 3, 4, 2, 5), (2, 2, 3)),
    ],
)
def test_induced_levels(p, diameters):
    edges = joint_edges(p)
    assert edges is not None
    for level, diameter in zip((Spec(p.n, p.k), Spec(p.n, p.k, p.w, p.l), p), diameters):
        subgraph = [(u, v) for u, v in edges if max(u, v) < level.size]
        assert subgraph == joint_edges(level)
        assert _python_diameter(level, subgraph) == check_graph(level, subgraph) == diameter


@pytest.mark.parametrize("quota", [2, 3])
def test_one_sparse_stage(quota):
    p = Spec(40, 20, 5, quota)
    edges = joint_edges(p)
    assert edges is not None
    assert check_graph(p, edges) == 3


@pytest.mark.parametrize(
    "p",
    [
        Spec(8, 3, 2, 1, 2, 2),
        Spec(10, 4, 3, 3, 3, 7),
        Spec(18, 8, 3, 2, 3, 6),
        Spec(24, 11, 4, 21, 3, 56),
    ],
)
def test_twins_on_block(p):
    (bound,) = block_bounds(p)
    assert bound.lo == bound.hi == 2
    assert bound.builder is not None
    edges = bound.builder(p)
    assert _python_diameter(p, edges) == check_graph(p, edges) == 2


@pytest.mark.parametrize("q", [6, 7, 8, 12, 13, 18])
def test_three_layers_loss_of_coverage(q):
    from engine.free_three import three_edges

    peak = q * q - q % 2
    for delta in range(1, q // 4 + 1):
        n = peak - 2 * delta
        for m in (q, q + 1):
            p = Spec(n, n - 1, 3, 1, 2, m)
            limits = block_bounds(p)
            diameter = 3 if m == q else 2
            assert any(bound.lo == bound.hi == diameter and "4.7" in bound.reason for bound in limits)
            assert check_graph(p, three_edges(p)) == diameter
        # Если уже для полных слоёв двух шагов мало, удаление рёбер не поможет.
        assert any(b.lo == 3 for b in block_bounds(Spec(n, n - 2, 3, 1, 2, q)))
    n = peak - 2 * (q // 4 + 1)
    assert not any("4.7" in b.reason for b in block_bounds(Spec(n, n - 1, 3, 1, 2, q)))


@pytest.mark.parametrize(
    "p,diameter",
    [
        (Spec(16, 8, 6, 45, 3, 5), 2),  # M не кратно C−1
        (Spec(62, 61, 3, 1, 2, 8), 3),
        (Spec(62, 61, 3, 1, 2, 9), 2),
        (Spec(36, 8, 3, 7, 3, 19), 2),
        (Spec(64, 32, 3, 2, 3, 2), 3),
    ],
)
def test_witness_without_threshold_search(p, diameter):
    from engine.free_minimum import minimize

    result = minimize(p, edges=True, seconds=5)
    assert result["checks"] == []
    assert result["minimum"] == result["witness_diameter"] == diameter
    assert check_graph(p, result["edges"]) == diameter
