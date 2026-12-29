"""Проверка парных конструкций по полным графам, без доверия формулам диаметра."""

import pytest

from engine.free_cylinder import _sum_pairs, _sum_three
from engine.free_model import Spec
from engine.free_pairs import pair_edges
from engine.free_witness import check_graph


def _check(p):
    edges = pair_edges(p)
    assert edges is not None
    assert len(edges) == p.size * p.degree // 2
    assert all(x < y for x, y in edges)
    return check_graph(p, edges)


@pytest.mark.parametrize(
    "p,diameter",
    [
        # Переходы по разностям, обе чётности N.
        (Spec(8, 3, 3, 9), 2),
        (Spec(11, 4, 4, 13), 2),
        # Переходы по отражениям. При N=12 цикл не сохраняет чётность.
        (Spec(12, 4, 3, 5), 2),
        (Spec(13, 4, 4, 7), 2),
        # Шаблоны prism_shifts._sums и prism_sums.even.
        (Spec(11, 4, 3, 4), 2),
        (Spec(14, 6, 3, 5), 2),
        # Покрытие между слоями неполно внутри слоя.
        (Spec(15, 4, 3, 4), 3),
    ],
)
def test_cylinders(p, diameter):
    assert _check(p) == diameter


@pytest.mark.parametrize(
    "p",
    [
        Spec(12, 4, 3, 5, 3, 13),  # обе дополнительные связи требуют половины переходов
        Spec(12, 4, 3, 5, 3, 72),  # одна квота полная
        Spec(12, 4, 3, 24, 3, 17),
        Spec(14, 6, 3, 5, 3, 15),
        Spec(11, 4, 4, 7, 2, 9),  # нечётная добавка, W*C/2 кратно C
        Spec(11, 4, 3, 4, 2, 8),  # W*C/2 не кратно C
        Spec(13, 4, 4, 8, 2, 9),
        Spec(8, 3, 3, 11, 3, 29),
        Spec(11, 4, 3, 10, 3, 26),
    ],
)
def test_blocks(p):
    assert _check(p) == 2


def test_all_small_guarantees():
    for n in range(8, 28):
        for k in range(3, n // 2):
            if n * k % 2:
                continue
            for q in range(2, n + 1):
                diameter = 2 if _sum_pairs(n, k, q) else 3 if _sum_three(n, k, q) else None
                if diameter is not None:
                    assert _check(Spec(n, k, 2, q)) <= diameter


def test_remainders():
    for w, c in ((3, 3), (4, 2), (3, 2)):
        for r in range(w - 1):
            for t in range(w * (c - 1)):
                assert _check(Spec(12, 4, w, 2 * (w - 1) + r, c, 2 * w * (c - 1) + t)) == 2


def test_unsupported():
    for p in (
        Spec(12, 4),
        Spec(12, 4, 3, 3),
        Spec(12, 4, 2, 3, 2, 3),
        Spec(50, 4, 2, 2),
        Spec(12, 6, 2, 2),
    ):
        assert pair_edges(p) is None
