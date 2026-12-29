"""Проверка построения оптимальных начальных колёс без ходов поиска."""

from math import isqrt

import pytest

from engine import _native

# Степени простых с q≥3 и q²+q+1≤4096, включая непростые порядки полей.
ORDERS = (3, 4, 5, 7, 8, 9, 11, 13, 16, 17, 19, 23, 25, 27, 29, 31, 32, 37, 41, 43, 47, 49, 53, 59, 61)


def search(n, k, *, steps=0, seed=3, state=b"", **options):
    """Запускает задачу P с заданными параметрами продолжения."""
    return _native.search(n, k, 1, 0, [], [], 0, 0, 0, seed, state, dict(steps=steps, **options))


def check_start(n, k, diameter=2):
    """Независимо проверяет простоту, степени и все расстояния по маскам смежности."""
    result = search(n, k)
    chords = result["chords"]
    assert result["steps"] == 0
    assert result["diameter"] == diameter and k < n - 1
    assert diameter == 2 or (diameter == 3 and n > k * k + 1)
    assert len(chords) == n * (k - 2) // 2
    rows = [(1 << ((i - 1) % n)) | (1 << ((i + 1) % n)) for i in range(n)]
    for i, j in chords:
        assert 0 <= i < j < n and not rows[i] & (1 << j)
        rows[i] |= 1 << j
        rows[j] |= 1 << i
    full = (1 << n) - 1
    for i, row in enumerate(rows):
        assert row.bit_count() == k
        reach = row | (1 << i)
        for _ in range(1, diameter):
            while row:
                bit = row & -row
                reach |= rows[bit.bit_length() - 1]
                row ^= bit
            row = reach
        assert reach == full


@pytest.mark.parametrize("q", ORDERS)
def test_projective_start(q):
    """Для чётного q требуется ещё одна отметка в силу чётности NK."""
    check_start(q * q + q + 1, q + 1 + (q % 2 == 0))


@pytest.mark.parametrize("q", [q for q in ORDERS if 2 * q * q <= 4096])
def test_field_rows(q):
    """Проверяет все порядки полей в допустимом диапазоне GRE."""
    k = q + (2 * ((q + 1) // 4) if q % 2 else q // 2)
    check_start(2 * q * q, k)
    if q in (8, 9, 25, 27):
        check_start(2 * q * q, k + 1)


@pytest.mark.parametrize("n", [130, 429, 513, 1000, 2047, 3072, 4095, 4096])
def test_ruler_start(n):
    """Проверяет чётные и нечётные порядки вплоть до предела GRE."""
    k = isqrt(3 * (n // 2)) + 4
    check_start(n, k + n * k % 2)


@pytest.mark.parametrize("n,k", [(20, 5), (22, 5), (24, 5), (22, 6), (23, 6), (4096, 80)])
def test_short_starts(n, k):
    """Проверяет сжатия K₃∗X₈ и линейки с малым числом отметок."""
    check_start(n, k)


@pytest.mark.parametrize("n", range(24, 35))
def test_shortened_cycles(n):
    """Контролирует каждое сжатие до начала поиска."""
    check_start(n, 4, diameter=3)


@pytest.mark.parametrize("n,k", [(24, 5), (31, 6), (50, 7), (134, 16)])
def test_resume(n, k):
    """Продолжение после перезапуска не должно заново создавать начальный граф."""
    options = dict(method="anneal", restart=19)
    full = search(n, k, steps=73, **options)
    first = search(n, k, steps=41, **options)
    last = search(n, k, steps=32, seed=221, state=first["state"], **options)
    assert first["steps"] + last["steps"] == full["steps"] == 73
    assert last["state"] == full["state"]
    assert last["chords"] == full["chords"]
    assert full["diameter"] == 2
    assert search(n, k, start="cyclic")["diameter"] > 2
