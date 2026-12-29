"""Запрет для свободного цилиндра и независимый свидетель точности."""

import networkx as nx

from engine.free_cuts import _proof, excluded
from engine.free_model import Spec


def test_exhaustion():
    assert _proof() == (196, 14, True)
    assert excluded(Spec(12, 3, 3, 1))
    for p in (Spec(10, 3, 3, 1), Spec(12, 4, 3, 1), Spec(12, 3, 3, 2), Spec(12, 3, 3, 1, 2, 1)):
        assert not excluded(p)


def test_four_steps_suffice():
    graph = nx.Graph()
    for layer in range(3):
        start = 12 * layer
        nx.add_cycle(graph, range(start, start + 12))
        for i in range(6):
            graph.add_edge(start + i, start + i + 6)
            graph.add_edge(start + 2 * i, (start + 12) % 36 + 2 * i + 1)
    assert all(degree == 4 for _, degree in graph.degree)
    assert nx.diameter(graph) == 4


def test_representatives():
    """Вместе орбиты покрывают все помеченные колёса без пересечений."""
    from engine.free_cuts import _wheels

    covered = set()
    for chords in _wheels():
        images = set()
        for start in range(12):
            for sign in (-1, 1):
                p = [(start + sign * i) % 12 for i in range(12)]
                images.add(tuple(sorted(tuple(sorted((p[x], p[y]))) for x, y in chords)))
        assert min(images) == chords
        assert not covered.intersection(images)
        covered.update(images)
    assert len(covered) == 3326


def test_cut_masks_and_force():
    """Без битовых масок проверяем выбор обоих принудительных концов."""
    from itertools import combinations

    from engine.free_cuts import _partitions, _profiles, _wheels

    data = _partitions()
    vertices = frozenset(range(12))
    count = retained = 0
    for chords in _wheels():
        graph = nx.cycle_graph(12)
        graph.add_edges_from(chords)
        neighbors = [set(graph[x]) for x in vertices]
        dist = dict(nx.all_pairs_shortest_path_length(graph))
        distant = [{j for j in vertices if dist[i][j] > 3} for i in vertices]
        right = {}
        for rest in combinations(range(1, 12), 5):
            u = frozenset((0, *rest))
            x = vertices - u
            if any(distant[i] & x for i in u):
                continue
            across = [neighbors[i] & (x if i in u else u) for i in range(12)]
            if not all(across):
                continue
            # Если i имеет единственного соседа j за разрезом, вынуждены
            # и i, и j, независимо от числа соседей j за разрезом.
            force = set()
            for i, row in enumerate(across):
                if len(row) == 1:
                    force.add(i)
                    force.update(row)
            free = {
                i for i in vertices if not distant[i] and all(dist[i][j] <= 2 for j in (x if i in u else u))
            }
            if not force <= free:
                continue
            for half in (u, x):
                right[half] = (force & half, free & half, sum(len(across[i]) == 3 for i in half))

        active = {
            u
            for u, (force, free, isolated) in right.items()
            if any(
                len(force) <= h <= len(free) and len(f) <= isolated <= len(t) for f, t, h in right.values()
            )
        }
        _, profiles, caps = _profiles(chords, data)
        assert set(caps) == {u for u in active if vertices - u in active}
        for u, summary in caps.items():
            f, free, isolated = right[u]
            two = sum(len(neighbors[i] & u) == 2 for i in u)
            need_two = 0
            for i in u:
                requirements = [{j} for j in distant[i]]
                requirements.extend(neighbors[j] & u for j in vertices - u if dist[i][j] > 2)
                if requirements and not set.intersection(*requirements):
                    need_two += 1
            assert summary == (len(f), isolated, len(free), two, need_two)
            count += 1
        sides = {(a, caps[vertices - u]) for u, a in caps.items()}
        triples = _direct(sides)
        assert set(profiles) == {u for u, a in caps.items() if (a, caps[vertices - u]) in triples}
        for u, rows in profiles.items():
            assert {i for i, row in zip(sorted(u), rows) if row[2]} == right[u][0]
            retained += 1
    assert (count, retained) == (660, 116)


def _direct(sides):
    """Проверяем тройки разрезов через все перестановки степеней."""
    from functools import cache
    from itertools import permutations, product

    def degrees(a):
        return [1] * a[3] + [3] * a[1] + [2] * (6 - a[3] - a[1])

    @cache
    def best(a, b):
        if any(s[0] > t[1] or t[1] > s[2] or s[4] > t[3] for s, t in ((a, b), (b, a))):
            return -1
        left = degrees(a)
        return max(
            (
                sum(x * y for x, y in zip(left, right))
                for right in set(permutations(degrees(b)))
                if all(min(x, y) != 1 or max(x, y) == 3 for x, y in zip(left, right))
            ),
            default=-1,
        )

    active = set()
    for (a, b), (c, d), (e, f) in product(sides, repeat=3):
        if (
            best(a, c) + sum(degrees(e)) >= 36
            and best(b, e) + sum(degrees(c)) >= 36
            and best(d, f) + sum(degrees(a)) >= 36
        ):
            active.add((a, b))
    return active


def test_timeout_never_fills_cache(monkeypatch):
    from engine import free_cuts

    monkeypatch.setattr(free_cuts, "_completed", False)
    ticks = (i / 10000 for i in range(1000))
    monkeypatch.setattr(free_cuts, "monotonic", lambda: next(ticks))
    p = Spec(12, 3, 3, 1)
    assert not excluded(p, deadline=0.0005)
    assert not free_cuts._completed
    assert excluded(p)


def test_native_matches_independent_proof(monkeypatch):
    import pytest

    from engine import free_cuts

    native = pytest.importorskip("engine._native")
    if not hasattr(native, "free_cuts_verified"):
        pytest.skip("Требуется пересборка нативной библиотеки")
    assert native.free_cuts_verified() == (_proof() == (196, 14, True))
    monkeypatch.setattr(free_cuts, "_completed", False)
    monkeypatch.setattr(free_cuts, "_proof", lambda *_: pytest.fail("Повторный обход"))
    assert excluded(Spec(12, 3, 3, 1))


def test_without_native_kernel(monkeypatch):
    import sys

    from engine import free_cuts

    monkeypatch.setitem(sys.modules, "engine._native", None)
    monkeypatch.setattr(free_cuts, "_completed", False)
    assert excluded(Spec(12, 3, 3, 1))
