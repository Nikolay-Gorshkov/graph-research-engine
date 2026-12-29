"""Независимый подсчёт таблиц q_ij = M_ij − 16 по лемме Бёрнсайда."""

from collections import Counter
from functools import cache
from itertools import combinations, permutations
from operator import itemgetter

from research.check_nine_lp import _tables

_VERTICES = tuple(range(6))
_PAIRS = tuple(combinations(_VERTICES, 2))


def _cycles(perm):
    remaining = set(_VERTICES)
    lengths = []
    while remaining:
        i = next(iter(remaining))
        length = 0
        while i in remaining:
            remaining.remove(i)
            i = perm[i]
            length += 1
        lengths.append(length)
    return tuple(sorted(lengths))


def _fixed(perm, degree):
    """Таблица неподвижна тогда и только тогда, когда веса постоянны на орбитах пар."""
    remaining = set(_PAIRS)
    orbits = []
    while remaining:
        edge = next(iter(remaining))
        incidence = [0] * 6
        while edge in remaining:
            remaining.remove(edge)
            i, j = edge
            incidence[i] += 1
            incidence[j] += 1
            edge = tuple(sorted((perm[i], perm[j])))
        orbits.append(tuple(incidence))

    # Такой порядок позволяет раньше обнаруживать недобор в уже закрытой строке.
    orbits.sort(reverse=True)

    @cache
    def count(pos, residual):
        if pos == len(orbits):
            return int(not any(residual))
        for vertex, need in enumerate(residual):
            if need and not any(row[vertex] for row in orbits[pos:]):
                return 0
        vector = orbits[pos]
        cap = min(a // b for a, b in zip(residual, vector) if b)
        return sum(
            count(pos + 1, tuple(a - weight * b for a, b in zip(residual, vector)))
            for weight in range(cap + 1)
        )

    result = count(0, (degree,) * 6)
    count.cache_clear()
    return result


def test_nine_tables_burnside():
    # Сопряжённые перестановки фиксируют одинаковое число таблиц.
    group = list(permutations(_VERTICES))
    classes = Counter(_cycles(p) for p in group)
    representatives = {_cycles(p): p for p in group}

    def burnside(degree):
        total = sum(size * _fixed(representatives[key], degree) for key, size in classes.items())
        assert total % len(group) == 0
        return total // len(group)

    # Вычитание единицы из всех 15 весов понижает сумму каждой строки на 5.
    # При минимуме ≥2 остаётся ровно одна равномерная таблица.
    all_tables = burnside(10)
    positive = burnside(5)
    counts = {0: all_tables - positive, 1: positive - 1}
    assert counts == {0: 2220, 1: 53}

    # Сверяем типы, суммы и минимальность представителя по всем 720 перестановкам,
    # не используя отсечения или канонизацию производственного кода.
    rows = _tables()
    assert len(set(rows)) == len(rows) == 2273
    assert Counter(map(min, rows)) == counts
    indices = {edge: n for n, edge in enumerate(_PAIRS)}
    actions = [itemgetter(*(indices[tuple(sorted((p[i], p[j])))] for i, j in _PAIRS)) for p in group]
    for row in rows:
        assert len(row) == len(_PAIRS)
        assert all(type(weight) is int and weight >= 0 for weight in row)
        assert all(sum(x for edge, x in zip(_PAIRS, row) if i in edge) == 10 for i in _VERTICES)
        assert row == min(action(row) for action in actions)
