"""Полная проверка фиксированных оснований на восьми вершинах и контроль бюджета."""

from itertools import combinations

import pytest

from engine import flip_pairs, rules, solver, three_layers
from engine.verify import check, rebuild


def _matchings(nodes):
    """Перебирает все паросочетания без отсекающих условий."""
    if not nodes:
        yield ()
        return
    a = nodes[0]
    for i, b in enumerate(nodes[1:], 1):
        for other in _matchings(nodes[1:i] + nodes[i + 1 :]):
            yield ((a, b), *other)


def test_all_matchings():
    """Перебирает 31 колесо и все 105 инволюций на каждом независимо от правил."""
    n = 8
    possible = tuple(_matchings(tuple(range(n))))
    assert len(possible) == 105
    total = 0
    results = set()
    for chords in possible:
        if any(b - a in (1, n - 1) for a, b in chords):
            continue
        total += 1
        adj = rebuild(n, 3, 1, 0, chords)
        found = False
        for match in possible:
            perm = {x: y for a, b in match for x, y in ((a, b), (b, a))}
            if all(perm[x] not in adj[x] for x in range(n)) and all(
                (x in adj[y]) != (perm[x] in adj[perm[y]])
                for x, y in combinations(range(n), 2)
                if perm[x] != y
            ):
                external = [
                    (i * n + x, j * n + perm[x]) for i, j in combinations(range(3), 2) for x in range(n)
                ]
                if check(n, 3, 3, 2, chords, external)["diameter"] == 2:
                    found = True
                    break
        answer = flip_pairs.find(adj)
        assert answer is not None and bool(answer) == found
        lb, cert = rules.bound(n, 3, 3, 2, h=chords)
        assert lb == (2 if found else 3)
        assert any(c["id"] == "flip_pairs" for c in cert) == (not found)
        results.add(lb)
        if check(n, 3, 1, 0, chords)["diameter"] == 2:
            check(n, 3, 3, 2, chords, solver._three_edges(n, 3, chords, 2), lb)
    assert total == 31 and results == {2, 3}


@pytest.mark.parametrize("k", [3, 4, 8, 39, 40, 47])
def test_constructed(k):
    """Числовой лимит не мешает поднять положительную конструкцию на её основании."""
    n = 2 * k + 2
    h, _ = three_layers.candidate(n, k)
    for base in (h, solver.canonical(n, 1, h, ())[0]):
        edges = solver._three_edges(n, k, base, 2)
        check(n, k, 3, 2, base, edges, 2)
    if n <= 80:
        rows = tuple(sum(1 << j for j in row) for row in rebuild(n, k, 1, 0, h))
        assert flip_pairs._search(rows, limit=1) is None
    else:
        assert flip_pairs.find(rebuild(n, k, 1, 0, h)) is None


def test_unknown(monkeypatch):
    """Отсутствие результата не является отрицательным свидетельством."""
    monkeypatch.setattr(flip_pairs, "find", lambda adj: None)
    chords = [(i, i + 4) for i in range(4)]
    assert rules.bound(8, 3, 3, 2, h=chords)[0] == 2
