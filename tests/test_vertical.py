"""Независимая проверка трёх групп и распределения расстояний."""

from itertools import product
from math import comb

import pytest

from research import check_vertical as vertical


@pytest.mark.parametrize("q", [3, 4, 5, 7, 8, 9, 11, 13, 16, 17, 19])
def test_three_groups(q):
    tour = vertical._tour(q)
    assert sorted(tour) == list(product(range(q), repeat=2))
    assert all(v == x for (_, v), (x, _) in zip(tour, tour[1:] + tour[:1]))
    result = vertical.check(q)
    assert sum(result["base"]) == comb(3 * q * q, 2)
    assert len(result["base"]) == 2 and len(result["full"]) == 4
    assert result["full"] == vertical.profile(q)
    assert result["swapped"] == vertical.swapped_profile(q)
    assert result["swapped"][3] == 4 * (q - 1) * (5 * q * q - 5 * q + 4)
    assert result["swapped"][:2] == result["full"][:2]
    assert sum(result["swapped"][2:]) == sum(result["full"][2:])
    assert result["improved"][3] == 4 * q * (5 * q * q - 10 * q + 2)
    if q >= 4:
        assert result["mixed"][3] == 20 * q**3 - 44 * q**2 + 28 * q - 16
        assert result["improved"][3] - result["mixed"][3] == 4 * (q - 1) * (q - 4)
    else:
        assert "mixed" not in result


@pytest.mark.parametrize("q", [3, 4, 5])
def test_profile_by_queue(q):
    """Обычный обход из всех источников без битовых масок."""
    n = 3 * q * q
    h, swap, improved, mix = vertical._construction(q)
    assert sum(x == swap[x] for x in range(n)) == q * q + 2 * q
    for mapping, profile in (
        (range(n), vertical.profile),
        (swap, vertical.swapped_profile),
        (improved, vertical.improved_profile),
        (mix, vertical.mixed_profile),
    ):
        if mapping is not None:
            assert all(mapping[mapping[x]] == x and mapping[x] % 3 == x % 3 for x in range(n))
            assert _queue(n, h, mapping) == profile(q)


def _queue(n, h, mapping):
    graph = [set() for _ in range(4 * n)]
    for i in range(4):
        for u, v in h:
            graph[i * n + u].add(i * n + v)
            graph[i * n + v].add(i * n + u)
        for x in range(n):
            neighbors = graph[i * n + x]
            neighbors.add(i * n + (x + 1) % n)
            neighbors.add(i * n + (x - 1) % n)
            neighbors.add((i ^ (1 + x % 3)) * n + mapping[x])
    counts = [0] * 4
    for start in range(4 * n):
        dist = {start: 0}
        queue = [start]
        for x in queue:
            for y in graph[x]:
                if y not in dist:
                    dist[y] = dist[x] + 1
                    queue.append(y)
                    if start < y:
                        counts[dist[x]] += 1
        assert len(dist) == 4 * n
    return counts


@pytest.mark.parametrize("q", [1, 6, 10, 12, 14, 15, 18])
def test_non_field(q):
    with pytest.raises(ValueError):
        vertical.wheel(q)


@pytest.mark.parametrize("q", [3, 4, 5, 7, 8, 9, 11, 13, 16, 17])
def test_native_profile(q):
    """Сверяем результат движка по рёбрам, не используя его метрики."""
    from engine import solver
    from research.check_groups import _matching, _profile, _wheel

    n = 3 * q * q
    record = solver.construct(n, 2 * q, 4, 1, include_edges=True)
    assert record["proved"] and record["diameter"] == 4
    rows = _wheel(n, 2 * q, record["chords"])
    distances = _profile(rows, _matching(n, 4, record["external"]))
    expected = vertical.mixed_profile(q) if q >= 4 else vertical.improved_profile(q)
    assert distances == expected
    assert distances[-1] < vertical.profile(q)[-1]


def test_plane_groups_scope():
    from engine import _native

    for q in (0, 1, 2, 37, 2**30):
        with pytest.raises(ValueError):
            _native.plane_groups(q)
    for q in (6, 10, 12, 14, 15, 18):
        assert _native.plane_groups(q) == ([], [])


@pytest.mark.parametrize("q", [3, 4, 5, 7, 11])
def test_arbitrary_bijections(q):
    """Проверка нижней оценки §9.6 на независимых биекциях без аффинных ограничений."""
    from itertools import combinations
    from random import Random

    from research.check_groups import _matching, _profile, _wheel

    rng = Random(20261229 + q)
    n = 3 * q**2
    rows = _wheel(n, 2 * q, vertical.wheel(q))
    for _ in range(12):
        links = []
        for i, j in combinations(range(4), 2):
            left = range((i ^ j) - 1, n, 3)
            right = list(left)
            rng.shuffle(right)
            links.extend((i * n + u, j * n + v) for u, v in zip(left, right, strict=True))
        hist = _profile(rows, _matching(n, 4, links))
        assert hist[:2] == vertical.profile(q)[:2]
        assert hist[3] >= vertical.affine_minimum(q)
        low = 8 * q * (q - 1) * (2 * q - 3)
        assert hist[3] >= low
        if q >= 4:
            assert (hist[3] - low) * (q + 1) >= 4 * q**2 * ((q - 1) ** 2 - 2 * q)
