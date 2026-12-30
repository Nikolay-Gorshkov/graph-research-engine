import pytest

from engine.free_joint import joint_edges
from engine.free_model import Spec
from engine.free_witness import check_graph


@pytest.mark.parametrize("s", [32, 72])
@pytest.mark.parametrize("l,m,diameter", [(3, 7, 3), (4, 6, 2), (3, 5, 3), (4, 5, 3), (3, 6, 3)])
def test_published_blocks(s, l, m, diameter):
    p = Spec(4 * s, s + 1, 3, l, 2, m)
    edges = joint_edges(p)
    assert edges is not None
    assert check_graph(p, edges) == diameter


@pytest.mark.parametrize(
    "p,diameter",
    [
        (Spec(8, 3), 2),
        (Spec(16, 8), 2),
        (Spec(128, 33, 3, 1), 3),
        (Spec(128, 33, 3, 3), 3),
        (Spec(128, 33, 3, 4), 2),
        (Spec(128, 33, 3, 256), 2),
        (Spec(20, 9, 4, 11, 3, 21), 2),
        (Spec(20, 9, 4, 59, 3, 159), 2),
        (Spec(80, 21, 3, 2), 3),
    ],
)
def test_witness(p, diameter):
    edges = joint_edges(p)
    assert edges is not None
    assert all(x < y for x, y in edges)
    assert check_graph(p, edges) == diameter


@pytest.mark.parametrize(
    "p",
    [
        Spec(10, 3),
        Spec(16, 3),
        Spec(124, 32, 3, 4, 2, 5),
        Spec(128, 63, 3, 3),
        Spec(128, 33, 3, 3, 2, 8),
    ],
)
def test_unsupported(p):
    assert joint_edges(p) is None
