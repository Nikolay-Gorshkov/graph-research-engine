"""Проверка поиска инволюции для фиксированного основания."""

from itertools import combinations, permutations
from random import Random

from engine.cover_pairs import find


def _involutions(n):
    for p in permutations(range(n)):
        if all(p[p[i]] == i for i in range(n)) and sum(p[i] == i for i in range(n)) == n % 2:
            yield p


def _covers(adj, p):
    return all(p[i] == j or j in adj[i] or p[j] in adj[p[i]] for i, j in combinations(range(len(p)), 2))


def test_small_graphs():
    # Исчерпывающий перебор всех помеченных графов, без гипотез о регулярности и диаметре.
    for n in range(1, 6):
        candidates = tuple(_involutions(n))
        edges = tuple(combinations(range(n), 2))
        for mask in range(1 << len(edges)):
            adj = [set() for _ in range(n)]
            for index, (i, j) in enumerate(edges):
                if mask >> index & 1:
                    adj[i].add(j)
                    adj[j].add(i)
            result = find(adj)
            expected = [p for p in candidates if _covers(adj, p)]
            assert result in expected if expected else result is None


def test_relabel_and_lift():
    # У дополнения один цикл. Проверяем не только инволюцию, но и все пары
    # цилиндра, включая две вершины с одним номером в разных слоях.
    rng = Random(2026)
    for n in range(6, 41):
        order = list(range(n))
        rng.shuffle(order)
        adj = [set(range(n)) - {i} for i in range(n)]
        for i, j in zip(order, order[1:] + order[:1]):
            adj[i].remove(j)
            adj[j].remove(i)
        p = find(adj)
        assert p and p == find(adj)
        assert all(p[p[i]] == i for i in range(n))
        assert sum(p[i] == i for i in range(n)) == n % 2
        assert _covers(adj, p)
        graph = [
            {a * n + j for j in adj[i]} | {b * n + p[i] for b in range(3) if a != b}
            for a in range(3)
            for i in range(n)
        ]
        for i, j in combinations(range(3 * n), 2):
            assert j in graph[i] or graph[i] & graph[j]


def test_dense_negative():
    # K_5,5 имеет диаметр два. Внутри доли всякая пара несмежна.
    # У пяти вершин одной доли хотя бы три образа попали в одну долю.
    # Из трёх соответствующих пар не более одной может быть парой инволюции.
    adj = [{j for j in range(10) if j // 5 != i // 5} for i in range(10)]
    assert find(adj) is None


def test_cyclic_fixed():
    """Квадрат восьмицикла требует выйти за пределы пар без неподвижных точек."""
    from engine import cover_pairs, solver, verify

    h = tuple((i, j) for i, j in combinations(range(8), 2) if j - i in (2, 6))
    adj = verify.rebuild(8, 4, 1, 0, h)
    assert find(adj) is None
    assert cover_pairs.cyclic(adj, 0) is None
    e = solver._three_edges(8, 4, h, 2)
    assert e == cover_pairs.cyclic(adj)
    verify.check(8, 4, 3, 2, h, e, expected=2)


def test_cyclic_coverage():
    """Сверяет сокращённый поиск с проверкой каждой перестановки без отсечений."""
    from engine.cover_pairs import cyclic

    n = 5
    edges = tuple(combinations(range(n), 2))
    for mask in range(1 << len(edges)):
        adj = [set() for _ in range(n)]
        for idx, (i, j) in enumerate(edges):
            if mask >> idx & 1:
                adj[i].add(j)
                adj[j].add(i)
        expected = any(
            all(
                len({p[j] for j in adj[i]} | adj[p[i]] | {p[i], p.index(p.index(i))}) == n for i in range(n)
            )
            for p in permutations(range(n))
        )
        assert bool(cyclic(adj)) == expected
