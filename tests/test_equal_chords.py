"""Сверка циклического построения с прямым перебором пар размеченных вершин."""

import csv
from collections import Counter

import pytest

from research.chordal import minimum
from research.equal_chords import TABLE, comparison, diameter, levels, matchings, ring, witness36


def pair_first(free, n, length):
    """Подбирает пару к первой свободной вершине независимо от разложения на циклы.

    @param free Вершины, не занятые выбранными хордами.
    @param n Порядок графа.
    @param length Требуемая длина по циклу.
    @return Допустимые множества хорд в порядке меньших концов.
    """
    if not free:
        yield ()
        return
    i = min(free)
    for j in free - {i}:
        if min(j - i, n - (j - i)) == length:
            for rest in pair_first(free - {i, j}, n, length):
                yield ((i, j), *rest)


@pytest.mark.parametrize("n", range(4, 37, 2))
def test_matching_set(n):
    """Проверяет в том числе нечётные компоненты и противоположные хорды.

    @param n Чётное число вершин.
    """
    for length in range(2, n // 2 + 1):
        expected = set(pair_first(set(range(n)), n, length))
        actual = list(matchings(n, length))
        assert len(actual) == len(expected)
        assert {tuple((i, j) for i, j in enumerate(p) if i < j) for p in actual} == expected
        if n > 4 and length % 2:
            assert ring(n, length) in actual


@pytest.mark.parametrize(("n", "length"), [(2, 1), (7, 3), (8, 1), (8, 5)])
def test_invalid_length(n, length):
    """Отклоняет неверный порядок и недопустимые длины.

    @param n Порядок графа.
    @param length Длина проверяемой хорды.
    """
    with pytest.raises(ValueError):
        list(matchings(n, length))


def test_series():
    """Сверяет оба минимума, все оптимальные шаги колец и границы серии."""
    output = comparison()
    assert output == TABLE.read_text(encoding="utf-8")
    rows = list(csv.DictReader(output.splitlines()))
    assert [int(x["N"]) for x in rows] == list(range(12, 37, 2))
    assert sum(int(x["matchings"]) for x in rows[:11]) == 767
    assert sum(int(x["matchings"]) for x in rows) == 1397
    assert [int(x["gap"]) for x in rows] == [0] * 12 + [1]
    assert rows[-1]["equal_lengths"] == "10 14"
    for row in rows:
        optimum, lengths = minimum(int(row["N"]))
        assert optimum == int(row["D_CR"])
        assert lengths == list(map(int, row["ring_lengths"].split()))


def test_period_four():
    """Проверяет конструкцию для 36 вершин и все конкурирующие нечётные шаги."""
    p = witness36()
    assert p in matchings(36, 10)
    assert {levels(p, i) for i in range(36)} == {(1, 3, 5, 8, 11, 8)}
    assert diameter(p) == 5
    assert [diameter(ring(36, a)) for a in range(3, 19, 2)] == [10, 7, 6, 6, 6, 6, 6, 9]
    counts = Counter(diameter(p) for p in matchings(36, 10))
    assert sum(counts.values()) == 4 and min(counts) == 5


def test_invalid_pair():
    """Проверяет направления хорд, кратные рёбра и диапазон начальной вершины."""
    with pytest.raises(ValueError):
        ring(36, 10)
    with pytest.raises(ValueError):
        diameter((2, 3, 1, 0))
    with pytest.raises(ValueError):
        diameter((1, 0, 3, 2))
    with pytest.raises(ValueError):
        levels(witness36(), 36)
