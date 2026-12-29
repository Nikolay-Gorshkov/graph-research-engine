"""Расширение паросочетаний при произвольной допустимой внешней степени."""

from collections import Counter
from itertools import combinations

import networkx as nx
import pytest

from engine import three_dense, three_layers, three_odd
from engine.codec import all_edges
from engine.extend_pairs import expand
from engine.flip_pairs import edges


@pytest.mark.parametrize("n", [4, 5, 6, 7, 8, 10])
def test_all_degrees(n):
    """Проверяет все остатки, обе чётности числа слоёв и край полного графа."""
    f = [n - 1 - i for i in range(n)]
    seed = edges(n, f)
    mixed = tuple((v, u) for u, v in reversed(seed))
    for w in range(3, 10):
        copies = {(a * n + i, b * n + f[i]) for a, b in combinations(range(w), 2) for i in range(n)}
        for l in range(w - 1, n * (w - 1) + 1):
            if n * w * l % 2:
                with pytest.raises(ValueError):
                    expand(n, w, l, seed)
                continue
            result = expand(n, w, l, mixed)
            assert len(set(result)) == len(result) == n * w * l // 2
            assert all(0 <= i // n < j // n < w for i, j in result)
            assert Counter(x for pair in result for x in pair) == dict.fromkeys(range(n * w), l)
            assert copies.issubset(result)


@pytest.mark.parametrize(
    "candidate,n,k",
    [
        (three_dense.candidate, 6, 4),
        (three_dense.candidate, 7, 4),
        (three_odd.candidate, 9, 4),
        (three_layers.candidate, 8, 3),
        (three_layers.candidate, 10, 4),
    ],
)
def test_diameter(candidate, n, k):
    """Сверяет три семейства через независимый обход исходного и расширенного графов."""
    h, seed = candidate(n, k)
    assert nx.diameter(nx.Graph(all_edges(n, 3, h, seed))) == 2
    for w in (3, 4, 5, 7):
        for l in (w - 1, w, 2 * w - 3, n * (w - 1) - 1, n * (w - 1)):
            if n * w * l % 2 == 0:
                result = expand(n, w, l, seed)
                assert nx.diameter(nx.Graph(all_edges(n, w, h, result))) == 2


def test_invalid_input():
    """Отклоняет подмену одного из паросочетаний и нарушение области параметров."""
    seed = edges(4, [1, 0, 3, 2])
    for w, l in ((2, 1), (3, 1), (3, 9)):
        with pytest.raises(ValueError):
            expand(4, w, l, seed)
    for invalid in (
        seed[:-1],
        seed + seed[:1],
        seed[:-1] + ((7, 11),),
        edges(4, [0, 1, 2, 3]),
        edges(4, [1, 2, 3, 0]),
    ):
        with pytest.raises(ValueError):
            expand(4, 5, 5, invalid)
