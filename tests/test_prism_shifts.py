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


def test_sums_boundary():
    for k in range(4, 38, 2):
        for n in (4 * k - 7, 4 * k - 5):
            if n <= 2 * k + 1:
                continue
            assert prism_shifts._width(n, k, 2) == 2
            check(n, k, 2)
            assert 4 * (k - 2) < n
    assert prism_shifts.applies(1937, 486, 2, 2)


@pytest.mark.parametrize(
    ("n", "k", "l"),
    [(11, 4, 2), (25, 8, 2), (65, 12, 4), (97, 14, 7), (101, 16, 11), (1295, 114, 6)],
)
def test_sums(n, k, l):
    assert prism_shifts._width(n, k, l)
    check(n, k, l)
    if n < 128:
        h, e = prism_shifts.candidate(n, k, l)
        verify.check(n, k, 1, 0, h, expected=2)
        verify.check(n, k, 2, l, h, e, expected=2)


def test_outside():
    for n, k, l in [(7, 3, 2), (10, 4, 1), (10, 4, 11), (11, 3, 3), (60, 6, 2), (80, 2, 2)]:
        assert prism_shifts.candidate(n, k, l) is None
        assert not prism_shifts.applies(n, k, 2, l)
    assert not prism_shifts.applies(10, 4, 3, 2)
