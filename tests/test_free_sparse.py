"""Проверка прямой конструкции на разреженных и полных переходах."""

import pytest

from engine.free_model import Spec
from engine.free_sparse import edges
from engine.free_witness import check_graph


@pytest.mark.parametrize(
    ("args", "diameter"),
    [
        ((4, 3, 8, 1), 4),  # Смежны не все пары слоёв.
        ((4, 3, 10, 1), 5),
        ((4, 3, 14, 3), 3),
        ((4, 3, 24, 17), 2),
        ((8, 3, 5, 6), 2),
        ((14, 3, 4, 3), 3),
        ((26, 3, 2, 1), 4),
        ((39, 6, 2, 3), 3),
    ],
)
def test_diameter(args, diameter):
    p = Spec(*args)
    result = edges(p)
    assert result == edges(p)
    assert check_graph(p, result) == diameter


def test_all_quotas():
    """В частности, оба размещения W/2 и неполный обход при нечётном W."""
    for n in range(4, 11):
        for k in range(3, n):
            if k * n % 2:
                continue
            for w in range(2, 8):
                for quota in range(1, n * (w - 1) + 1):
                    if n * w * quota % 2:
                        continue
                    p = Spec(n, k, w, quota)
                    result = edges(p)
                    assert all(0 <= x < y < p.size for x, y in result)
                    assert 1 <= check_graph(p, result) < p.size


def test_only_cylinder():
    assert edges(Spec(4, 3)) is None
    assert edges(Spec(4, 3, 2, 1, 2, 1)) is None
