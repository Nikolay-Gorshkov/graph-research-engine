"""Подъём, сохранение разметки, старые реестры и перенос по изоморфизму."""

from functools import partial
from itertools import combinations

import networkx as nx
import pytest

from engine import _native as core
from engine import archive, audit, layer_design, layer_lift, planner, rules, solver
from engine.codec import all_edges, pairs, ring


def _wheel(*cycles):
    """Строит канонические хорды по заданным обходам циклов дополнения."""
    n = sum(map(len, cycles))
    edges = set(combinations(range(n), 2)) - set(ring(n))
    for cycle in cycles:
        for a, b in zip(cycle, cycle[1:] + cycle[:1], strict=True):
            edges.remove((min(a, b), max(a, b)))
    return solver.canonical(n, 1, edges, ())[0]


def _session(db):
    """Создаёт изолированную тестовую сессию."""
    return db.execute("INSERT INTO sessions(started,status) VALUES('t','run')").lastrowid


@pytest.mark.parametrize("w", range(4, 13))
def test_native_start_and_lift(w):
    """Проверяет старт P и диаметр цилиндра независимым обходом NetworkX."""
    n, k = 2 * w - 2, 2 * w - 5
    h = tuple(core.search(n, k, 1, 0, (), (), 0, 2, 0, 0, b"", {})["chords"])
    assert nx.is_connected(nx.complement(nx.Graph(ring(n) + h)))
    e, stats = layer_lift.construct(n, k, w, h)
    assert stats["cycles"] == (n,)
    assert (e, stats) == layer_lift.construct(n, k, w, h)
    expected = 4 if w % 3 == 2 else 3
    assert nx.diameter(nx.Graph(all_edges(n, w, h, e))) == expected
    assert solver.verified(n, k, w, 1, h, e)[2] == expected


@pytest.mark.parametrize(
    "cycles,expected",
    [
        (((0, 2, 4), (1, 3, 5)), 4),
        (((0, 2, 4), (6, 1, 5, 7, 3)), 4),
        (((0, 2, 4, 6), (8, 1, 3, 9, 7, 5)), 4),
        (((0, 2, 4, 6), (8, 10, 1, 3), (5, 7, 9, 11)), 3),
    ],
)
def test_fixed_wheel(cycles, expected):
    """Охватывает треугольники, разные длины, нечётность и удвоенные тройки."""
    n = sum(map(len, cycles))
    h = _wheel(*cycles)
    k, w = n - 3, n // 2 + 1
    e, _ = layer_lift.construct(n, k, w, h)
    witness = solver.verified(n, k, w, 1, h, e)
    assert witness[0] == h
    assert witness[2] == expected == rules.bound(n, k, w, 1, 2, h)[0]
    assert nx.diameter(nx.Graph(all_edges(n, w, h, e))) == expected


def test_unknown_does_not_exclude_three(monkeypatch):
    """Конструкция для неизвестного исхода не является сертификатом невозможности."""
    h = _wheel((0, 2, 4, 1, 5, 3))
    monkeypatch.setattr(layer_design, "design", lambda _: None)
    e, stats = layer_lift.construct(6, 3, 4, h)
    assert stats["design"] == "unknown"
    assert rules.bound(6, 3, 4, 1, 2, h)[0] == 3
    assert solver.verified(6, 3, 4, 1, h, e)[2] <= 4
    with pytest.raises(ValueError):
        layer_lift.construct(6, 3, 5, h)


def test_existing_parent_with_wrong_type(tmp_path):
    """Q может добавить основание, но фиксированная R сохраняет свои хорды."""
    with archive.writer(tmp_path) as db:
        sid = _session(db)
        p = archive.ensure(db, sid, 6, 3)
        h = _wheel((0, 2, 4), (1, 3, 5))
        archive.publish(db, sid, p, [solver.verified(6, 3, 1, 0, h, ())], "Образец", 0, {})
        q = archive.ensure(db, sid, 6, 3, 4, 1, parent=p["id"])
        ref = archive.remember(db, 6, 3, h, 2)
        r = archive.ensure(db, sid, 6, 3, 4, 1, ref, q["id"])
        for t, expected in [(r, 4), (q, 3)]:
            job = solver.prepare(db, sid, archive.task(db, t["id"]), planner.DEFAULTS, 10)
            assert job["key"] == "construct"
            out = solver.work(job)
            assert not out["done"] and not out["state"]
            solver.commit(db, sid, job, out)
            current = archive.task(db, t["id"])
            assert current["proved"] and not current["complete"]
            assert current["ub"] == expected
        assert archive.graph(db, r["id"])["chords"] == h
        assert len(archive.parents(db, p)) == 2
        audit.audit(db)


@pytest.mark.parametrize("w", [4, 5])
def test_reconstruct_with_open_exact_checkpoint(tmp_path, monkeypatch, w):
    """Улучшает старую R с 3…4 или 3…5 до 4, затем продолжает исходный обход каталога."""
    with archive.writer(tmp_path) as db:
        sid = _session(db)
        n, k = 2 * w - 2, 2 * w - 5
        h = _wheel(tuple(range(0, n, 2)), tuple(range(1, n, 2)))
        ref = archive.remember(db, n, k, h, 2)
        cfg = planner.DEFAULTS | dict(engine="exact", nodes=1, strategy="catalog")
        with monkeypatch.context() as old:
            old.setattr(archive, "bound", partial(rules.bound, disabled={"triple_count", "link_cycles"}))
            r = archive.ensure(db, sid, n, k, w, 1, ref)
            # Переходы по циклу слоёв.
            e = tuple((n * a + i, n * ((a + 1) % w) + i + 1) for a in range(w) for i in range(0, n, 2))
            archive.publish(db, sid, r, [solver.verified(n, k, w, 1, h, e)], "Образец", 0, {})
            job = solver.prepare(db, sid, r, cfg, 50)
            job["key"] = "exact"
            solver.commit(db, sid, job, solver.work(job))
        r = archive.task(db, r["id"])
        assert (r["lb"], r["ub"]) == (3, w)
        state = archive.checkpoint(db, r["id"], "exact")
        assert state[0]
        audit.audit(db)
        job = solver.prepare(db, sid, r, cfg, 50)
        assert job["key"] == "construct"
        solver.commit(db, sid, job, solver.work(job))
        r = archive.task(db, r["id"])
        assert (r["lb"], r["ub"], r["complete"]) == (4, 4, 0)
        assert archive.checkpoint(db, r["id"], "exact") == state
        resume = solver.prepare(db, sid, r, cfg, 50)
        assert resume["key"] == "exact" and resume["state"] == state[0]
        solver.commit(db, sid, resume, solver.work(resume))
        audit.audit(db)


def test_cycle_isomorphism_and_catalog_transfer(tmp_path):
    """Совмещает циклы без сохранения разметки и переносит полный каталог при N>10."""
    a = _wheel((0, 2, 4, 6, 8, 10, 7, 5, 3, 1, 11, 9))
    b = _wheel((0, 6, 4, 2, 8, 10, 7, 5, 3, 1, 11, 9))
    other = _wheel((0, 2, 4, 6), (8, 10, 1, 3), (5, 7, 9, 11))
    assert a != b and solver.isomorphism(12, a, other) is None
    phi = solver.isomorphism(12, a, b)
    assert pairs((phi[i], phi[j]) for i, j in ring(12) + a) == pairs(ring(12) + b)
    # Перенос произвольного нетривиального свидетеля обратим на классах.
    e, _ = layer_lift.construct(12, 9, 7, a)
    inverse = tuple(phi.index(i) for i in range(12))
    e = solver.canonical(12, 7, a, e)[1]
    image = e
    for mapping, h in [(phi, b), (inverse, a)]:
        vertices = [12 * s + mapping[i] for s in range(7) for i in range(12)]
        raw = [(vertices[i], vertices[j]) for i, j in image]
        image = solver.verified(12, 9, 7, 1, h, raw, 3)[1]
    assert image == e
    with archive.writer(tmp_path) as db:
        sid = _session(db)
        p = archive.ensure(db, sid, 12, 9)
        wheels = [solver.verified(12, 9, 1, 0, h, ()) for h in (a, b)]
        archive.publish(db, sid, p, wheels, "Образцы", 0, {})
        q = archive.ensure(db, sid, 12, 9, 2, 12, parent=p["id"])
        cfg = planner.DEFAULTS | dict(strategy="catalog")
        for key in ("construct", "transfer"):
            job = solver.prepare(db, sid, archive.task(db, q["id"]), cfg, 50)
            assert job["key"] == key
            solver.commit(db, sid, job, solver.work(job))
            assert archive.task(db, job["t"]["id"])["complete"]
        audit.audit(db)
