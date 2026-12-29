"""Явные проверки двух слоёв с ограничением на суммы."""

import pytest

from engine import prism_shifts, prism_sums, verify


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


def _reflected(n, k, l):
    """Проверяет публичный конструктор и диаметры через BFS."""
    assert prism_sums.applies(n, k, l)
    h, e = prism_shifts.candidate(n, k, l)
    verify.check(n, k, 1, 0, h, expected=2)
    verify.check(n, k, 2, l, h, e, expected=2)


def test_reflection_odd():
    """В частности N=13 со специальной перестановкой петель."""
    for k in range(4, 18, 2):
        n = 4 * k - 3
        _reflected(n, k, 2)
        assert not prism_sums.applies(n, k - 2, 2)
        assert n > 2 * (2 * (k - 2) + 1)


@pytest.mark.parametrize("n", [12, 14, 16, 18, 20, 22, 24, 26, 34, 40])
def test_reflection_even(n):
    k = (n + 3) // 4 + 1
    _reflected(n, k, 2)
    _reflected(n, n // 2 - 1, 2)
    assert not prism_sums.applies(n, k - 1, 2)


def test_reflection_steps():
    """Проверяет разности, отсутствие лишних петель и защиту гамильтонова цикла."""
    for n in range(13, 154):
        if n % 2 and n % 8 != 5:
            continue
        k = (n + 3) // 4 + int(n % 2 == 0)
        sums, repairs, order = prism_sums._odd_reflection(n) if n % 2 else prism_sums._even_reflection(n, k)
        assert len(sums) == k
        assert len({(i - j) % n for i in sums for j in sums}) == n
        x = sums | {(s + 1) % n for s in sums}
        assert len(x | {(-s) % n for s in x}) == n
        assert sorted(u for pair in repairs for u in pair) == [i for i in range(n) if 2 * i % n in sums]
        assert all((u + v) % n not in sums for u, v in repairs)
        assert sorted(order) == list(range(n))
        for u, v in zip(order, order[1:] + order[:1], strict=True):
            assert (u + v) % n in sums or (u, v) in repairs or (v, u) in repairs
