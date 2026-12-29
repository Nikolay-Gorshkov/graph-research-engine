"""Независимая конечная проверка препятствия для M=3."""

from itertools import permutations, product

import pytest

from engine.free_model import Spec
from engine.free_six import excludes_two


def test_six_scope():
    assert excludes_two(Spec(6, 3, 3, 1, 2, 3))
    assert excludes_two(Spec(6, 3, 3, 1, 5, 3))
    assert not excludes_two(Spec(6, 3, 3, 1))
    assert not excludes_two(Spec(6, 3, 3, 2, 2, 2))
    assert not excludes_two(Spec(6, 3, 3, 1, 2, 4))
    assert not excludes_two(Spec(6, 5, 3, 1, 2, 3))


def _placements(chords):
    """Все перестановки цикла и трёх хорд, в том числе меняющие половины."""
    edges = list(chords) + [(i, (i + 1) % 6) for i in range(6)]
    return {tuple(sorted(tuple(sorted((f[i], f[j]))) for i, j in edges)) for f in permutations(range(6))}


def _representatives(placements, halves):
    """На выбранных половинах свободны все перестановки трёх концов."""
    remaining = set(placements)
    while remaining:
        edges = remaining.pop()
        yield edges
        for perm in product(permutations(range(3)), repeat=len(halves)):
            label = list(range(6))
            for half, order in zip(halves, perm):
                for i in range(3):
                    label[half + i] = half + order[i]
            remaining.discard(tuple(sorted(tuple(sorted((label[i], label[j]))) for i, j in edges)))


@pytest.mark.parametrize("chords,count", [([(0, 3), (1, 4), (2, 5)], 10), ([(0, 2), (1, 4), (3, 5)], 60)])
def test_all_placements(chords, count):
    wheels = _placements(chords)
    assert len(wheels) == count
    # В каждом слое первая половина соединена со второй следующего.
    # На каждом паросочетании можно одинаково менять метки обоих концов.
    # У A свободны обе половины, у B после выбора A только первая.
    choices = _representatives(wheels, (0, 3)), _representatives(wheels, (0,)), wheels
    for layers in product(*choices):
        adj = [set() for _ in range(18)]
        for layer, edges in enumerate(layers):
            for i, j in edges:
                adj[6 * layer + i].add(6 * layer + j)
                adj[6 * layer + j].add(6 * layer + i)
            for i in range(3):
                x = 6 * layer + i
                y = (x + 9) % 18
                adj[x].add(y)
                adj[y].add(x)
        missing = [set(range(18)) - row.union(*(adj[j] for j in row)) for row in adj]
        # Оценка упаковки через все рёбра, лежащие хотя бы в одном
        # треугольнике. Локальные величины r_x и e_x не используются.
        edges = sum(map(len, missing)) // 2
        incidence = sum(sum(not row.isdisjoint(missing[j]) for j in row) // 2 for row in missing)
        assert incidence // 3 < edges - 36
