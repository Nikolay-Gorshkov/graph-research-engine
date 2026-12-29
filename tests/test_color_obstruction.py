"""Независимые проверки ограничений и построений при W=3, L=2."""

from itertools import combinations, permutations
from random import Random

from engine import rules, solver
from engine.color_obstruction import _possible, construct, find


def _join(s, parts):
    """Независимая доля плюс компоненты, заданные своими множествами соседей."""
    n = s + sum(map(len, parts))
    adj = [set(range(s, n)) for _ in range(s)]
    for part in parts:
        start = len(adj)
        adj.extend(set(range(s)) | {start + v for v in row} for row in part)
    return adj


def _diameter(adj, edges):
    n = len(adj)
    graph = [{a * n + v for v in row} for a in range(3) for row in adj]
    assert len(set(edges)) == 3 * n
    for v, w in edges:
        assert 0 <= v < w < 3 * n and v // n != w // n
        graph[v].add(w)
        graph[w].add(v)
    assert {len(row) for row in graph} == {len(adj[0]) + 2}
    diameter = 0
    for start in range(3 * n):
        seen = frontier = {start}
        steps = 0
        while len(seen) < 3 * n:
            frontier = set.union(*(graph[v] for v in frontier)) - seen
            assert frontier
            seen = seen | frontier
            steps += 1
        diameter = max(diameter, steps)
    return diameter


def test_boundary():
    rng = Random(231)
    for s in range(6, 25, 2):
        part = [set(range(s - 2)) - {v, v ^ 1} for v in range(s - 2)]
        base = _join(s, [part, part])
        labels = list(range(len(base)))
        rng.shuffle(labels)
        adj = [{labels.index(v) for v in base[x]} for x in labels]
        assert find(adj) is None
        assert _diameter(adj, construct(adj)) == 2

    # Все 2-регулярные графы на восьми вершинах с точностью до изоморфизма.
    for lengths in [(8,), (3, 5), (4, 4)]:
        parts = [[{(v - 1) % r, (v + 1) % r} for v in range(r)] for r in lengths]
        adj = _join(6, parts)
        feasible = lengths == (4, 4)
        assert (find(adj) is None) == feasible
        assert _diameter(adj, construct(adj)) == (2 if feasible else 3)

    # На самой границе при нечётном s=5 и ниже границы.
    for s, r in [(5, 6), (7, 8), (31, 32)]:
        adj = _join(s, [[{v ^ 1} for v in range(r)]])
        assert find(adj)["reason"] == "boundary"
        assert _diameter(adj, construct(adj)) == 3


def test_boundary_solver():
    # Цикл обходит две части по очереди, каждую начинает после вершины I.
    for s in (6, 8, 10, 12):
        size = s - 2
        n = s + 2 * size
        part = [set(range(size)) - {v, v ^ 1} for v in range(size)]
        base = _join(s, [part, part])
        order = []
        for start in (s, s + size):
            order.extend(range(start, start + size, 2))
            order.extend(range(start + 1, start + size, 2))
        cycle = [x for i in range(s) for x in (i, order[i])] + order[s:]
        adj = [{cycle.index(v) for v in base[x]} for x in cycle]
        assert all((v + 1) % n in adj[v] for v in range(n))
        h = tuple((v, w) for v, w in combinations(range(n), 2) if w in adj[v] and 1 < w - v < n - 1)
        assert rules.bound(n, 2 * size, 3, 2, 2, h)[0] == 2
        assert _diameter(adj, solver._three_edges(n, 2 * size, h, 2)) == 2


def test_degree_and_colors():
    # K_6,6 с подразделением трёх рёбер через общую новую вершину.
    adj = _join(6, [[set() for _ in range(6)]])
    adj.append(set())
    for i in range(3):
        adj[i].remove(i + 6)
        adj[i + 6].remove(i)
        adj[12].update((i, i + 6))
        adj[i].add(12)
        adj[i + 6].add(12)
    assert find(adj)["reason"] == "degree"
    assert construct(adj) is None

    # Три доли по семь вершин. Между каждой парой долей удалён 1-фактор.
    adj = [{v for v in range(21) if v // 7 != u // 7 and v % 7 != u % 7} for u in range(21)]
    witness = find(adj)
    assert witness["reason"] == "colors"
    assert sorted(sum(witness["groups"], [])) == list(range(21))
    for group in [witness["independent"], *witness["groups"]]:
        assert all(not adj[v].intersection(group) for v in group)
    assert len(witness["independent"]) > 2 * len(witness["groups"])


def test_image():
    chords = [
        (5, 7, 9, 10),
        (4, 6, 8, 11),
        (5, 7, 10, 12),
        (6, 9, 11, 12),
        (7, 9, 12),
        (7, 8),
        (10, 11),
        (),
        (10, 12),
        (11,),
    ]
    adj = [{(v - 1) % 13, (v + 1) % 13} for v in range(13)]
    for v, row in enumerate(chords):
        for w in row:
            adj[v].add(w)
            adj[w].add(v)
    assert all(len(row) == 6 for row in adj)
    assert all(v in adj[w] or adj[v] & adj[w] for v, w in combinations(range(13), 2))
    assert find(adj, budget=0) is None
    assert find(adj) == {"reason": "image", "independent": [0, 2, 4, 6, 8]}
    h = tuple((v, w) for v, row in enumerate(chords) for w in row)
    assert rules.bound(13, 6, 3, 2, 2, h, disabled=("color_obstruction",))[0] == 2
    assert rules.bound(13, 6, 3, 2, 2, h)[0] == 3
    # Наличие 2-плекса само по себе недостаточно. У вершины 11 один сосед
    # в I, а вне обоих кандидатов нет вершины с ≤2 пропусками до образа.
    images = [
        set(d) for d in combinations(range(13), 5) if all(len(adj[v].intersection(d)) >= 3 for v in d)
    ]
    assert len(images) == 2
    assert len(adj[11] & {0, 2, 4, 6, 8}) == 1
    assert all(len(d - adj[v]) >= 3 for d in images for v in set(range(13)) - d)


def test_images_brute_force():
    # Прямая проверка всех кандидатов и всех биекций снаружи без сортировки.
    rng = Random(212)
    for n in range(5, 10):
        for _ in range(32):
            adj = [set() for _ in range(n)]
            for v, w in combinations(range(n), 2):
                if w >= 4 and rng.randrange(3):
                    adj[v].add(w)
                    adj[w].add(v)
            supply = [len(adj[v] & set(range(4))) for v in range(4, n)]
            possible = False
            for candidate in combinations(range(n), 4):
                d = set(candidate)
                if any(len(d - adj[v]) > 2 for v in d):
                    continue
                spare = sum(len(d - adj[v]) == 1 for v in d)
                for order in permutations(set(range(n)) - d):
                    excess = [max(0, len(d - adj[v]) - a) for v, a in zip(order, supply)]
                    if max(excess) <= 1 and sum(excess) <= spare:
                        possible = True
                        break
                if possible:
                    break
            rows = [sum(1 << v for v in row) for row in adj]
            assert _possible(rows, 15, 4096) == possible


def test_next_boundary():
    rng = Random(213)
    # Дополнение остатка состоит из пар и одного из четырёх вариантов ядра.
    for h in range(3, 18, 2):
        for core in [
            [],
            [(0, 1), (0, 2), (0, 3)],
            [(0, 1), (1, 2), (2, 3)],
            [(0, 1), (1, 2), (3, 4), (4, 5)],
        ]:
            count = 1 + max((w for _, w in core), default=-1)
            if count > h + 1:
                continue
            x = [set(range(h)) - {v} for v in range(h)]
            y = [set(range(h + 1)) - {v} for v in range(h + 1)]
            for a, b in core + [(i, i + 1) for i in range(count, h + 1, 2)]:
                y[a].remove(b)
                y[b].remove(a)
            if core:
                x[0].remove(1)
                x[1].remove(0)
            base = _join(h + 2, [x, y])
            a = h + 2
            for b, row in enumerate(y, start=2 * h + 2):
                for _ in range(h - 1 - len(row)):
                    base[a].add(b)
                    base[b].add(a)
                    a += 1
            order = rng.sample(range(len(base)), len(base))
            adj = [{order.index(v) for v in base[w]} for w in order]
            assert all(len(row) == 2 * h + 1 for row in adj)
            assert find(adj) is None
            assert _diameter(adj, construct(adj)) == 2


def test_next_boundary_negative():
    # N=18, K=11. Две части K5 с двумя пропущенными парами допускают
    # образ I по отдельности. Три биекции согласовать уже нельзя.
    part = [set(range(5)) - {v, v ^ 1} for v in range(5)]
    adj = _join(7, [part, part, [set()]])
    for a, b in [(0, 10), (1, 10), (5, 10), (6, 10), (2, 7), (3, 8)]:
        adj[a + 7].add(b + 7)
        adj[b + 7].add(a + 7)
    assert all(len(row) == 11 for row in adj)
    assert max(sum(w in adj[v] for v, w in combinations(d, 2)) for d in combinations(range(7, 18), 5)) == 8
    assert find(adj) == {"reason": "boundary", "independent": list(range(7))}
    assert _diameter(adj, construct(adj)) == 3


def test_next_boundary_solver():
    for s, d in ((5, 2), (7, 3)):
        size = 2 * s - 3
        n = s + size
        # F = C7 или квадрат C11. В последнем случае нет почти полной пятёрки.
        part = [{(v + i) % size for i in range(-d + 1, d) if i} for v in range(size)]
        base = _join(s, [part])
        cycle = [x for i in range(s) for x in (i, i + s)] + list(range(2 * s, n))
        adj = [{cycle.index(v) for v in base[x]} for x in cycle]
        assert all((v + 1) % n in adj[v] for v in range(n))
        h = tuple((v, w) for v, w in combinations(range(n), 2) if w in adj[v] and 1 < w - v < n - 1)
        assert rules.bound(n, size, 3, 2, 2, h)[0] == d
        assert _diameter(adj, solver._three_edges(n, size, h, 2)) == d
