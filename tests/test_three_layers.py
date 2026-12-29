"""Два независимых способа проверки конструкции и контроль отключения правила."""

from itertools import combinations

import pytest

from engine import _native, archive, audit, codec, rules, solver, three_layers, verify


def test_order_obstruction():
    """Перебирает достижимые чётности исходящих степеней всех турниров на M парах."""
    for m in range(4, 13):
        attainable = {0}
        for i, j in combinations(range(m), 2):
            attainable = {mask ^ (1 << v) for mask in attainable for v in (i, j)}
        assert (0 in attainable) == (m % 4 in (0, 1))


@pytest.mark.parametrize("k", range(3, 25))
def test_distances(k):
    """Проверяет все рёбра, тип межслойных биекций, оба диаметра и свойство антиморфизма."""
    n = 2 * k + 2
    h, e = three_layers.candidate(n, k)
    target = 2 if k % 4 in (0, 3) else 3
    assert verify.check(n, k, 1, 0, h)["diameter"] == 2
    assert verify.check(n, k, 3, 2, h, e)["diameter"] == target
    assert _native.diameter(3 * n, codec.all_edges(n, 3, h, e), "bfs") == target
    external = set(e)
    perm = {u: v - n for u, v in e if u < n <= v < 2 * n}
    for i in range(n):
        assert perm[perm[i]] == i
        assert (perm[i] == i) == (target == 3)
        for a, b in combinations(range(3), 2):
            assert (a * n + i, b * n + perm[i]) in external
    if target == 2:
        adj = verify.rebuild(n, k, 1, 0, h)
        for i in range(n):
            assert perm[i] not in adj[i]
            transformed = {perm[j] for j in adj[perm[i]]}
            assert transformed == set(range(n)) - adj[i] - {i, perm[i]}


def test_scope_and_rule():
    assert three_layers.candidate(6, 2) is None
    for k in range(3, 80):
        n = 2 * k + 2
        assert three_layers.candidate(n + 2, k) is None
        lb, cert = rules.bound(n, k, 3, 2, cap=2)
        assert lb == (2 if k % 4 in (0, 3) else 3)
        assert any(r["id"] == "three_layers" for r in cert) == (lb == 3)
        weaker, legacy = rules.bound(n, k, 3, 2, cap=2, disabled=("three_layers",))
        assert weaker == 2
        assert all(r["id"] != "three_layers" for r in legacy)
        for args in [(n, k, 3, 1), (n, k, 4, 2), (n - 2, k, 3, 2)]:
            assert all(r["id"] != "three_layers" for r in rules.bound(*args)[1])


@pytest.mark.parametrize("k", [3, 4, 5, 6, 7, 8, 11, 12])
def test_three_layers_solver(tmp_path, k):
    """Q должна иметь проверенную верхнюю и совпадающую нижнюю границу без флага полноты."""
    n = 2 * k + 2
    cfg = dict(engine="auto", strategy="proof", batch=64, seed=20261229)
    with archive.writer(tmp_path) as db, db:
        db.execute("INSERT INTO sessions(id,started,status) VALUES(1,'test','running')")
        p = archive.ensure(db, 1, n, k)
        start = solver.prepare(db, 1, p, cfg, 0)
        solver.commit(db, 1, start, solver.work(start))
        q = archive.ensure(db, 1, n, k, 3, 2, parent=p["id"])
        job = solver.prepare(db, 1, q, cfg, 0)
        assert job["key"] == "construct"
        solver.commit(db, 1, job, solver.work(job))
        t = archive.task(db, q["id"])
        assert t["proved"] and not t["complete"]
        assert t["lb"] == t["ub"] == (2 if k % 4 in (0, 3) else 3)
        audit.audit(db)


@pytest.mark.parametrize(
    ("n", "k"),
    [(4, 3), (6, 3), (7, 4), (8, 4), (9, 4), (10, 6), (11, 6), (12, 9), (17, 8), (24, 12), (33, 22)],
)
def test_dense_solver(tmp_path, n, k):
    """Проверяет границу N≤2K+1 через реальный путь P → Q → R и аудит реестра."""
    cfg = dict(engine="auto", strategy="proof", batch=64, seed=20261229)
    with archive.writer(tmp_path) as db, db:
        db.execute("INSERT INTO sessions(id,started,status) VALUES(1,'test','running')")
        p = archive.ensure(db, 1, n, k)
        start = solver.prepare(db, 1, p, cfg, 0)
        solver.commit(db, 1, start, solver.work(start))
        q = archive.ensure(db, 1, n, k, 3, 2, parent=p["id"])
        job = solver.prepare(db, 1, q, cfg, 0)
        assert job["key"] == "construct"
        solver.commit(db, 1, job, solver.work(job))
        t = archive.task(db, q["id"])
        assert t["proved"] and t["lb"] == t["ub"] == 2
        audit.audit(db)


@pytest.mark.parametrize(
    ("n", "k", "w", "l"),
    [(8, 3, 4, 3), (10, 4, 5, 5), (10, 4, 5, 17), (8, 4, 5, 7), (9, 4, 6, 9), (11, 6, 5, 8), (9, 4, 4, 27)],
)
def test_involution_lift_solver(tmp_path, n, k, w, l):
    """Проверяет полную цепочку с канонизацией до и после расширения между слоями."""
    cfg = dict(engine="auto", strategy="proof", batch=64, seed=20261229)
    with archive.writer(tmp_path) as db, db:
        db.execute("INSERT INTO sessions(id,started,status) VALUES(1,'test','running')")
        p = archive.ensure(db, 1, n, k)
        start = solver.prepare(db, 1, p, cfg, 0)
        solver.commit(db, 1, start, solver.work(start))
        q = archive.ensure(db, 1, n, k, w, l, parent=p["id"])
        job = solver.prepare(db, 1, q, cfg, 0)
        out = solver.work(job)
        assert out["stats"]["construction"] == "three_layers"
        solver.commit(db, 1, job, out)
        t = archive.task(db, q["id"])
        assert t["proved"] and t["lb"] == t["ub"] == 2
        audit.audit(db)
