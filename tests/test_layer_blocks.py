"""Проверка конструкций в фиксированной нумерации, в Q и при граничных размерах."""

from itertools import combinations

import networkx as nx
import pytest

from engine import archive, audit, layer_blocks, planner, rules, solver
from engine.codec import all_edges
from engine.verify import check, rebuild


def test_balanced():
    """Проверяет локальные неравенства и степени для обоих вариантов округления."""
    count = 0
    for m in range(3, 10):
        for s in range(3, 10):
            n, w = m * s, m + 1
            for k in range((s // 2 + 1) * (m - 1), n - 2):
                if n * k % 2:
                    continue
                count += 1
                h, e = layer_blocks.candidate(n, k, w)
                adj = rebuild(n, k, 1, 0, h)
                assert all(
                    sum(x % m == j for x in row) > s // 2
                    for i, row in enumerate(adj)
                    for j in range(m)
                    if i % m != j
                )
                assert {x for edge in e for x in edge} == set(range(n * w))
                assert len(e) * 2 == n * w
                if n * w <= 100:
                    check(n, k, w, 1, h, e, 3)
    assert count == 632


@pytest.mark.parametrize("n,k,w", [(9, 4, 4), (12, 6, 4), (15, 6, 4), (16, 6, 5), (21, 10, 4), (20, 13, 5)])
def test_block_distance(n, k, w):
    """Измеряет диаметр независимо от GRE и проверяет перенос канонической разметки."""
    h, e = layer_blocks.candidate(n, k, w)
    assert nx.diameter(nx.Graph(all_edges(n, w, h, e))) == 3
    assert rules.bound(n, k, w, 1, 2, h)[0] == 3
    base, _ = solver.canonical(n, 1, h, ())
    check(n, k, w, 1, base, solver._block_edges(n, k, w, base), 3)


@pytest.mark.parametrize(
    "n,w", [(4, 5), (4, 7), (4, 8), (4, 9), (5, 12), (6, 11), (6, 12), (7, 50), (8, 16), (14, 23), (16, 27)]
)
def test_complete(n, w):
    """Включает оба случая компенсации степеней в большей и меньшей частях."""
    h = [(x, y) for x, y in combinations(range(n), 2) if y - x not in (1, n - 1)]
    e = layer_blocks.construct(n, n - 1, w, h)
    expected = rules.bound(n, n - 1, w, 1, 1, h)[0]
    assert nx.diameter(nx.Graph(all_edges(n, w, h, e))) == expected


@pytest.mark.parametrize(
    "n,k,w,d",
    [
        (6, 4, 9, 4),
        (6, 3, 9, 5),
        (6, 4, 10, 5),
        (6, 5, 10, 4),
        (6, 5, 11, 5),
        (6, 5, 12, 4),
        (4, 3, 16, 6),
        (4, 3, 17, 6),
        (7, 6, 50, 5),
        (8, 7, 66, 6),
        (57, 56, 3250, 5),
    ],
)
def test_boundary(n, k, w, d):
    """Проверяет смену условий, в том числе исключения в теореме Хоффмана и Синглтона."""
    assert rules.bound(n, k, w, 1)[0] == d


@pytest.mark.parametrize(
    "n,k,w,d",
    [
        (7, 4, 4, 3),
        (16, 6, 5, 3),
        (18, 8, 6, 4),
        (25, 8, 6, 4),
        (30, 16, 7, 3),
        (6, 5, 11, 5),
        (6, 4, 9, 4),
    ],
)
def test_solver(tmp_path, n, k, w, d):
    """Выполняет старт P и Q с повторной проверкой записанного основания и сертификата."""
    with archive.writer(tmp_path) as db:
        sid = db.execute("INSERT INTO sessions(started,status) VALUES('t','run')").lastrowid
        p = archive.ensure(db, sid, n, k)
        for t in (p, None):
            if t is None:
                t = archive.ensure(db, sid, n, k, w, 1, parent=p["id"])
            job = solver.prepare(db, sid, t, planner.DEFAULTS, 100)
            assert job["key"] == "construct"
            solver.commit(db, sid, job, solver.work(job))
        q = archive.task(db, t["id"])
        assert q["proved"] and not q["complete"] and q["lb"] == q["ub"] == d
        audit.audit(db)
