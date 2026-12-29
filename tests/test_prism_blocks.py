"""Достижимость в прямой конструкции на Wt копиях."""

from itertools import product

import pytest

from engine import _native, codec, prism_blocks, rules, solver, verify


def check(n, k, w, l):
    a, e = prism_blocks.candidate(n, k, w, l)
    verify.rebuild(n, k, w, l, a, e)
    assert _native.diameter(n, codec.all_edges(n, 1, a, ())) == 2
    assert _native.diameter(n * w, codec.all_edges(n, w, a, e)) == 2


def test_new_minimum_degree():
    # N=2h, h≡1 (mod 4). Обе границы используют D(H)=2.
    for r in range(2, 32):
        n = 8 * r + 2
        k = 2 * r + 1
        assert rules.moore(n, k - 1) > 2 or rules.bound(n, k - 1, 2, 2, cap=2)[0] >= 3
        assert rules.bound(n, k, 2, 2, cap=2)[0] == 2
        check(n, k, 2, 2)
    assert prism_blocks.parts(10, 3, 2, 2) is None
    check(10, 4, 2, 2)
    assert solver._selected(74, 19, 2, 2)[0] is not None


def test_cycle_and_degree():
    # Запускаем все четыре остатка, в том числе малые особые 4,6,7.
    for h, t in product(range(4, 27), range(2, 7)):
        if (h, t) == (5, 2):
            continue
        n = h * t
        degree = (h // 4) * 2 + (0, 0, 1, 2)[h % 4] + t - 1
        if degree * 2 + 1 >= n:
            continue
        check(n, degree, 2, t)


@pytest.mark.parametrize(
    ("h", "t", "w"), [(6, 3, 3), (8, 3, 4), (9, 2, 3), (7, 4, 5), (11, 3, 5), (12, 4, 5)]
)
def test_residues(h, t, w):
    n = h * t
    k0 = prism_blocks._degree(h) + t - 1
    for k, l in product(range(k0, min(n // 2, k0 + t)), range(t * (w - 1), (t + 2) * (w - 1))):
        if not (n * k % 2 or n * w * l % 2):
            check(n, k, w, l)
