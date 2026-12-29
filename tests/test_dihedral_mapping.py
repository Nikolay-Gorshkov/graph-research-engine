"""Проверка точного порядка выбора переноса основания в solver.canonical."""

from itertools import combinations
from random import Random

import pytest

from engine import _native
from engine.codec import pairs
from engine.dihedral import mapping


def previous(n, raw, target):
    """Прямой перебор из исходной версии возвращает именно первую перестановку."""
    for step in (1, -1):
        for start in range(n):
            pi = [(step * i + start) % n for i in range(n)]
            if pairs((pi[a], pi[b]) for a, b in raw) == target:
                return pi
    raise ValueError("Не найден перенос нумерации")


def chords(n):
    """Возвращает все позиции хорд вне выделенного цикла."""
    return [(u, v) for u in range(n) for v in range(u + 2, n) if v - u < n - 1]


@pytest.mark.parametrize("n", (4, 5, 6, 7))
def test_every_partial_mapping_to_canonical(n):
    edges = chords(n)
    for size in range(len(edges) + 1):
        for raw in combinations(edges, size):
            target = tuple(_native.canon(n, 1, raw))
            assert mapping(n, raw, target) == previous(n, raw, target)


@pytest.mark.parametrize("n", (12, 63, 96))
def test_priority_and_both_directions(n):
    rng = Random(n)
    edges = chords(n)
    for raw in (
        ((1, 4),),
        pairs((i, (i + 2) % n) for i in range(0, n, 3)),
        pairs(rng.sample(edges, n // 2)),
        pairs(rng.sample(edges, len(edges) - n)),
    ):
        for step, start in ((1, n - 1), (-1, 0), (-1, n - 1)):
            target = pairs(((step * a + start) % n, (step * b + start) % n) for a, b in raw)
            assert mapping(n, raw, target) == previous(n, raw, target)


def test_no_dihedral_mapping():
    for target in ((), ((0, 3),)):
        with pytest.raises(ValueError, match="Не найден перенос нумерации"):
            mapping(12, ((0, 2),), target)


def test_long_period_and_stabilizer():
    n = 4096
    raw = ((0, n // 2),)
    target = ((n // 2 - 1, n - 1),)
    assert mapping(n, raw, target) == [(i + n // 2 - 1) % n for i in range(n)]


def test_external_labels_with_multiple_valid_maps():
    from engine.solver import canonical

    # Периодическое основание допускает несколько переносов. Внешние рёбра
    # различают позиции, так что выбора произвольного из них недостаточно.
    n, w = 12, 3
    raw = pairs((i, (i + 3) % n) for i in range(1, n, 2))
    external = [(0, 14), (3, 25), (17, 26), (19, 35)]
    target = tuple(_native.canon(n, 1, raw))
    pi = previous(n, raw, target)

    def transfer(v):
        return v // n * n + pi[v % n]

    moved = [(transfer(u), transfer(v)) for u, v in external]
    assert canonical(n, w, raw, external) == (target, tuple(_native.canon(n, w, moved)))
