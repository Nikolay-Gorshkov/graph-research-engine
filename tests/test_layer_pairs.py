"""Контрольный обход для конструкций на графах K_N без паросочетания."""

from itertools import combinations

import networkx as nx
import pytest

from engine import archive, audit, layer_pairs, planner, rules, solver
from engine.codec import all_edges


def _wheel(n):
    """Использует паросочетание, отличное от набора диаметров."""
    half = n // 2
    missing = {(i, half + (1 - i if i < 2 else i)) for i in range(half)}
    h = [(i, j) for i, j in combinations(range(n), 2) if j - i not in (1, n - 1) and (i, j) not in missing]
    return solver.canonical(n, 1, h, ())[0]


@pytest.mark.parametrize("n", [6, 8, 10, 12])
def test_pairs(n):
    """Сверяет степени и расстояния со сторонней реализацией BFS."""
    h = _wheel(n)
    for w in range(n // 2 + 2, 2 * n + 1):
        assert layer_pairs.applies(n, n - 2, w, 1)
        edges = layer_pairs.construct(n, w, h)
        assert sorted(x for pair in edges for x in pair) == list(range(n * w))
        assert all(i // n != j // n for i, j in edges)
        graph = nx.Graph(all_edges(n, w, h, edges))
        expected = 4 if 2 * w <= 3 * n else 5
        assert nx.diameter(graph) == expected
        assert rules.bound(n, n - 2, w, 1, 2, h)[0] == expected


@pytest.mark.parametrize("n,w", [(6, 5), (6, 9), (6, 10), (6, 12), (8, 18), (10, 24), (14, 32)])
def test_solver_pairs(tmp_path, n, w):
    """Проверяет сохранение разметки и статусов, в том числе при свободных переходах."""
    h = _wheel(n)
    with archive.writer(tmp_path) as db:
        sid = db.execute("INSERT INTO sessions(started,status) VALUES('t','run')").lastrowid
        ref = archive.remember(db, n, n - 2, h, 2)
        r = archive.ensure(db, sid, n, n - 2, w, 1, ref)
        job = solver.prepare(db, sid, r, planner.DEFAULTS, 20)
        out = solver.work(job)
        assert not out["done"] and not out["state"]
        solver.commit(db, sid, job, out)
        r = archive.task(db, r["id"])
        assert r["proved"] and not r["complete"]
        assert r["ub"] == (4 if 2 * w <= 3 * n else 5)
        assert archive.graph(db, r["id"])["chords"] == h
        audit.audit(db)


def test_scope():
    """Проверяет ограничения на размеры и на степень."""
    for args in [(6, 4, 4, 1), (6, 4, 13, 1), (6, 4, 18, 1), (6, 3, 5, 1), (6, 4, 5, 2)]:
        assert not layer_pairs.applies(*args)
    with pytest.raises(ValueError):
        layer_pairs.construct(6, 13, _wheel(6))
