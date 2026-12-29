"""Явные проверки двух слоёв чётного порядка с ограничением на суммы."""

import pytest

from engine import prism_sums, verify


def _check(n, k, l):
    h, e = prism_sums.even(n, k, l)
    for graph in (verify.rebuild(n, k, 1, 0, h), verify.rebuild(n, k, 2, l, h, e)):
        masks = [sum(1 << j for j in row) for row in graph]
        for i, row in enumerate(graph):
            seen = (1 << i) | masks[i]
            for j in row:
                seen |= masks[j]
            assert seen.bit_count() == len(graph)


@pytest.mark.parametrize("d", [2, 3, 4, 5])
def test_even_boundary(d):
    """Охватывает все r, чётные и нечётные числа пар петель."""
    for q in (2, 3, 4, 5):
        for r in range(1, 2 * d + 1):
            m = (q - 1) * 2 * d + r
            k = 2 * q + d - int(r == 1)
            if k < m:
                assert prism_sums.applies(2 * m, k, d)
                _check(2 * m, k, d)


def test_even_extension():
    """Проверяет добор степени и переходов, включая сохранение последней пары."""
    for m in (9, 10, 11, 12, 17, 18, 19, 20):
        for l in (2, 3, 2 * m - 1, 2 * m):
            _check(2 * m, m - 1, l)


@pytest.mark.parametrize(
    "n,k,l", [(26, 7, 2), (21, 7, 2), (24, 12, 2), (24, 9, 1), (24, 9, 25), (-8, 3, 2)]
)
def test_outside(n, k, l):
    assert not prism_sums.applies(n, k, l)
    assert prism_sums.even(n, k, l) is None
