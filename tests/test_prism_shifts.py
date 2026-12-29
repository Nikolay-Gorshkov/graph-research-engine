"""Два одинаковых колеса. Проверка конструкций через явные графы и BFS."""

from collections import Counter

import pytest

from engine import _native, codec, prism_shifts, verify


def check(n, k, l):
    h, e = prism_shifts.candidate(n, k, l)
    assert prism_shifts.applies(n, k, 2, l) == (l != n - 1)
    verify.rebuild(n, k, 2, l, h, e)
    assert _native.diameter(n, codec.all_edges(n, 1, h, ())) == 2
    assert _native.diameter(2 * n, codec.all_edges(n, 2, h, e)) == 2


def test_boundary():
    for k in range(3, 36):
        n = 2 * k + 2
        for l in {2, 3, n - 1, n}:
            check(n, k, l)
    for k in range(3, 1024):
        assert prism_shifts.applies(2 * k + 2, k, 2, 2)


def test_all_small_graphs():
    # Увеличение степени переходов не должно лишить нас уже найденной конструкции.
    for n in range(8, 26):
        for k in range(3, n // 2):
            if k * n % 2:
                continue
            found = False
            for l in range(2, n + 1):
                candidate = prism_shifts.candidate(n, k, l)
                if candidate is None:
                    assert not found
                    continue
                found = True
                h, e = candidate
                verify.check(n, k, 1, 0, h, expected=2)
                verify.check(n, k, 2, l, h, e, expected=2)


@pytest.mark.parametrize(
    ("n", "k", "l"),
    [
        (11, 4, 2),
        (17, 6, 3),
        (25, 8, 2),
        (147, 40, 3),
        (301, 100, 2),
        (776, 100, 8),
        (1391, 100, 16),
    ],
)
def test_beyond_boundary(n, k, l):
    check(n, k, l)


def test_extend_noninvertible():
    # Множитель 4 имеет четыре прообраза, дополнительные биекции тоже
    # должны работать при числе добавлений, не кратном четырём.
    for l in range(4, 17):
        e = prism_shifts._edges(16, l, 4, range(4))
        assert len(set(e)) == 16 * l
        assert Counter(i for pair in e for i in pair) == dict.fromkeys(range(32), l)


@pytest.mark.parametrize("sign", (-1, 1))
def test_odd_square(sign):
    for b in range(3, 23):
        n = 4 * b * b + sign
        k = b * b + (b + 2 if sign > 0 else 3 * b)
        if n <= 2 * k + 1:
            continue
        steps, t, shifts = prism_shifts._square(n, k)
        s = {0, *steps, *(n - i for i in steps)}
        assert len(s) == k + 1 and 1 in s
        assert len({(i + j) % n for i in s for j in s}) == n
        reach = s | {i * t % n for i in s}
        assert len({(i + j) % n for i in reach for j in shifts}) == n
        if b <= 9:
            check(n, k, 2)


@pytest.mark.parametrize(("k", "l"), [(314, 3), (180, 5), (180, 6), (156, 7)])
def test_grid(k, l):
    n = 36**2 - 1
    steps, t, shifts = prism_shifts._grid(n, k, l)
    assert t == 36 and 1 in steps
    s = {0, *steps, *(n - i for i in steps)}
    assert len({(i + j) % n for i in s for j in s}) == n
    reach = s | {i * t % n for i in s}
    assert len({(i + j) % n for i in reach for j in shifts}) == n
    if l == 6:
        assert len(shifts) < l
        check(n, k, l)


def test_outside():
    for n, k, l in [(7, 3, 2), (10, 4, 1), (10, 4, 11), (11, 3, 3), (60, 6, 2), (80, 2, 2)]:
        assert prism_shifts.candidate(n, k, l) is None
        assert not prism_shifts.applies(n, k, 2, l)
    assert not prism_shifts.applies(10, 4, 3, 2)
