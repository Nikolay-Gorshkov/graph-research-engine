"""Локальная проверка h₄ за пределами аффинных биекций."""

from functools import reduce
from itertools import combinations
from operator import or_

import pytest

from research import check_vertical as vertical
from research.check_groups import _matching, _profile, _wheel


@pytest.mark.parametrize("q", [3, 4, 5, 7])
def test_transpositions(q):
    """Меняем два образа на любом одном из шести рёбер между слоями."""
    n = 3 * q**2
    h, _, improved, mixed = vertical._construction(q)
    perm = mixed or improved
    rows = _wheel(n, 2 * q, h)
    edges = {
        (i, j): [(i * n + x, j * n + perm[x]) for x in range((i ^ j) - 1, n, 3)]
        for i, j in combinations(range(4), 2)
    }
    mate = _matching(n, 4, (pair for block in edges.values() for pair in block))
    start = _profile(rows, mate)[3]
    assert start == vertical.affine_minimum(q)

    # Для целей вне переходящей группы остаются два вида трёхшаговых
    # путей. Обозначим внутренний шаг H, переход между слоями T.
    adj = [{i * n + x for x in row} for i in range(4) for row in rows]
    masks = [sum(1 << x for x in row) for row in adj]
    hth = [reduce(or_, (masks[mate[x]] for x in row)) for row in adj]
    tht = [sum(1 << mate[x] for x in adj[y]) for y in mate]
    covered = [(a | b).bit_count() for a, b in zip(hth, tht, strict=True)]
    assert sum(4 * q**2 - count for count in covered) == 2 * start

    def branch(a, b):
        # На исходной паре слоёв меняется HTH. Считаем только от
        # первого слоя, чтобы каждую неупорядоченную пару учесть раз.
        loss = 0
        for x in adj[a] - adj[b]:
            keep = reduce(or_, (masks[mate[z]] for z in adj[x] if z != a), tht[x])
            loss += covered[x] - (keep | masks[mate[b]]).bit_count()
        # На остальных парах меняется THT от концов переставленных
        # рёбер. У их партнёров внутренние соседи не меняют переходов.
        for x, y in ((a, b), (mate[a], mate[b])):
            loss += covered[x] - (hth[x] | tht[y]).bit_count()
        return loss

    best = []
    for block in edges.values():
        changes = [(branch(a, b) + branch(b, a), a, b) for (a, _), (b, _) in combinations(block, 2)]
        best.append(min(changes)[0])
        # Для обоих крайних случаев проверяем все расстояния с нуля.
        for delta, a, b in (min(changes), max(changes)):
            other = mate.copy()
            other[a], other[b] = mate[b], mate[a]
            other[mate[a]], other[mate[b]] = b, a
            assert _profile(rows, other)[3] == start + delta
    assert min(best) == (8 if q == 3 else 4 * q**2 - 14 * q + 6)
