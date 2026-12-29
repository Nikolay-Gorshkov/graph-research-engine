"""Проверка раскраски слоёв без использования метрик конструктора."""

from collections import deque
from itertools import combinations

import pytest

from engine import archive, audit, layer_coloring, rules, solver


def _diameter(n, k, w, h, e):
    """Восстанавливает все смежности и запускает независимый BFS из каждой вершины."""
    adj = [set() for _ in range(n * w)]

    def edge(x, y):
        assert x != y and y not in adj[x]
        adj[x].add(y)
        adj[y].add(x)

    for t in range(w):
        for i in range(n):
            edge(t * n + i, t * n + (i + 1) % n)
        for i, j in h:
            assert 0 <= i < j < n
            edge(t * n + i, t * n + j)
    assert all(len(row) == k for row in adj)
    for x, y in e:
        assert 0 <= x < y < n * w and x // n != y // n
        edge(x, y)
    assert all(len(row) == k + (w > 1) for row in adj)
    result = 0
    for start in range(n * w):
        dist = {start: 0}
        queue = deque([start])
        while queue:
            u = queue.popleft()
            for v in adj[u]:
                if v not in dist:
                    dist[v] = dist[u] + 1
                    queue.append(v)
        assert len(dist) == n * w
        result = max(result, max(dist.values()))
    return result


@pytest.mark.parametrize("m", [4, 5, 6, 7])
def test_series(m):
    """Охватывает все допустимые N малых порядков и границы обоих алгоритмов."""
    k, w = 2 * m - 2, m + 1
    for n in range(2 * m + 1, m * m + 2):
        data = layer_coloring.candidate(n, k, w)
        if n * w % 2 or n < 2 * m + 2 or n > m * m or n == 3 * m or (m, n) == (4, 16):
            assert data is None
            continue
        h, e = data
        assert _diameter(n, k, 1, h, ()) == 2
        assert _diameter(n, k, w, h, e) == 4
        assert rules.bound(n, k, w, 1, cap=2)[0] == 4


def test_rook():
    """Проверяет восстановление строк и столбцов при каждом числе удалённых клеток."""
    m, w = 5, 6
    for d in range(m + 1):
        n = m * m - d
        h, e = layer_coloring._rook(n, m)
        assert _diameter(n, 8, 1, h, ()) == 2
        assert _diameter(n, 8, w, h, e) <= 4


@pytest.mark.parametrize("n", [18, 22, 25])
def test_solver(tmp_path, n):
    """Через P и Q проверяет оба конструктора и границу между минимумом и полнотой."""
    cfg = dict(engine="auto", strategy="proof", batch=64, seed=20261229)
    with archive.writer(tmp_path) as db, db:
        db.execute("INSERT INTO sessions(id,started,status) VALUES(1,'test','running')")
        p = archive.ensure(db, 1, n, 8)
        first = solver.prepare(db, 1, p, cfg, 0)
        solver.commit(db, 1, first, solver.work(first))
        q = archive.ensure(db, 1, n, 8, 6, 1, parent=p["id"])
        job = solver.prepare(db, 1, q, cfg, 0)
        assert job["key"] == "construct"
        result = solver.work(job)
        solver.commit(db, 1, job, result)
        answer = archive.task(db, q["id"])
        assert answer["lb"] == answer["ub"] == 4
        assert answer["proved"] and not answer["complete"]
        audit.audit(db)


def test_exceptional_color():
    """Ни одна пара не доминирует, но два непокрытых конца уходят в один слой."""
    h = [(i, i + 4) for i in range(4)]
    closed = [{i, (i - 1) % 8, (i + 1) % 8, (i + 4) % 8} for i in range(8)]
    assert all(len(a | b) < 8 for a, b in combinations(closed, 2))
    e = layer_coloring.construct(8, 3, 4, h)
    assert _diameter(8, 3, 4, h, e) == 4


def test_miss_is_not_impossibility():
    """Отклонение пробных цветов не исключает достижимую четвёрку."""
    h = [(0, 3), (1, 4), (2, 5)]
    assert layer_coloring.construct(6, 3, 5, h) is None
    e = [
        (0, 16),
        (1, 19),
        (2, 7),
        (3, 26),
        (4, 11),
        (5, 28),
        (6, 13),
        (8, 15),
        (9, 21),
        (10, 17),
        (12, 24),
        (14, 23),
        (18, 25),
        (20, 27),
        (22, 29),
    ]
    assert _diameter(6, 3, 5, h, e) == 4
