"""Проверка канонизации по полному действию диэдральной группы."""

from itertools import combinations
from random import Random

import pytest

from engine import _native


def check(n, chords):
    """Проверяет метки, кратность минимума и размер орбиты независимо от ядра."""
    images = [
        tuple(sorted(tuple(sorted(((a + s * u) % n, (a + s * v) % n))) for u, v in chords))
        for a in range(n)
        for s in (-1, 1)
    ]
    actual = _native.symmetry_info(n, 1, chords)
    minimum = min(images)
    assert tuple(actual["canonical"]) == minimum
    assert actual["stabilizer"] == images.count(minimum)
    assert actual["orbit"] == len(set(images))


@pytest.mark.parametrize("n", (4, 5, 6, 7))
def test_all_partial_chords(n):
    edges = [(i, j) for i in range(n) for j in range(i + 2, n) if j - i != n - 1]
    for k in range(len(edges) + 1):
        for chords in combinations(edges, k):
            check(n, chords)


def test_periods_and_reflections():
    rng = Random(20261229)
    for n in (8, 9, 12, 21, 28, 32, 63, 64):
        pairs = [(j, i) for i in range(n) for j in range(i + 2, n) if j - i != n - 1]
        rng.shuffle(pairs)
        check(n, pairs[:n])
        for p in (1, 2, 3, 4, 7):
            if n % p:
                continue
            chords = {
                tuple(sorted(((i + a) % n, (j + a) % n))) for i, j in pairs[:3] for a in range(0, n, p)
            }
            check(n, sorted(chords))


def test_long_word_and_empty_set():
    for n in (128, 4096):
        for chords in ([], [(i, i + n // 2) for i in range(n // 2)]):
            result = _native.symmetry_info(n, 1, chords)
            assert result["canonical"] == chords
            assert result["stabilizer"] == 2 * n
