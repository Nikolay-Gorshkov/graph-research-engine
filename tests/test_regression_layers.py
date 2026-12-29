"""Попытки опровергнуть границы и полноту каталога четырёх призм."""

import json
import sqlite3

import pytest

from engine import archive, audit, evidence, planner, rules, six_catalog, solver
from research.regression_layers import BIPARTITE, OLD_RULES, PRISM, distances, layers, regression, support


@pytest.fixture
def db():
    """Создаёт независимую сессию в оперативной памяти."""
    conn = sqlite3.connect(":memory:")
    conn.row_factory = sqlite3.Row
    conn.execute("PRAGMA foreign_keys=ON")
    conn.executescript(archive.SCHEMA)
    conn.execute("INSERT INTO sessions(id,started,status) VALUES(1,'test','running')")
    try:
        yield conn
    finally:
        conn.close()


def test_reference_archive():
    """Проверяет все 5908 свидетелей и контрольную сумму старых выводов."""
    values = regression()["groups"]
    assert [values[k]["rows"] for k in "PQR"] == [113, 244, 5551]
    assert [values[k]["old_equal"] for k in "PQR"] == [109, 229, 5191]
    for k, expected in zip("PQR", (110, 234, 5259), strict=True):
        assert values[k]["new_equal"] >= expected


@pytest.mark.parametrize(
    "args,old,new,name",
    [
        ((8, 3, 3, 2, 2, ((0, 4), (1, 5), (2, 6), (3, 7))), 2, 3, "flip_pairs"),
        ((8, 3, 3, 2, 2, ((0, 2), (1, 5), (3, 6), (4, 7))), 2, 2, None),
        ((8, 3, 3, 2, 2), 2, 2, None),
        ((12, 5, 3, 2, 2), 2, 3, "three_layers"),
        ((14, 6, 3, 2, 2), 2, 3, "three_layers"),
        ((8, 3, 4, 1, 2), 3, 4, "layer_groups"),
        ((11, 4, 4, 3, 2), 2, 3, "four_layers"),
        ((6, 3, 4, 1, 2, BIPARTITE), 3, 4, "link_cycles"),
        ((6, 3, 4, 1, 2, PRISM), 3, 3, None),
        ((8, 5, 5, 1, 2), 3, 4, "triple_count"),
        ((7, 4, 4, 1, 2, ((0, 2), (0, 3), (1, 4), (1, 5), (2, 6), (3, 5), (4, 6))), 3, 4, "odd_cycles"),
        ((30, 8, 5, 1, 2), 3, 4, "group_capacity"),
        ((10, 6, 5, 1, 2), 3, 4, "near_capacity"),
        ((16, 8, 5, 1, 2), 3, 3, None),
        ((20, 8, 6, 1, 2), 3, 4, "near_capacity"),
        ((20, 8, 6, 1, 3), 3, 3, None),
        ((6, 5, 14, 1, 1), 4, 5, "layer_support"),
        ((4, 3, 7, 1, 1), 4, 5, "layer_support"),
        ((4, 3, 8, 1, 1), 4, 4, "layer_support"),
        ((4, 3, 15, 1, 1), 5, 5, "layer_support"),
        ((4, 3, 16, 1, 1), 5, 6, "layer_support"),
        ((4, 3, 17, 1, 1), 5, 6, "layer_support"),
        ((4, 3, 18, 1, 1), 5, 6, "layer_support"),
        ((6, 5, 36, 1, 1), 5, 6, "layer_support"),
        ((7, 6, 50, 1, 1), 5, 5, "layer_support"),
        ((7, 6, 52, 1, 1), 5, 6, "layer_support"),
        ((57, 56, 3250, 1, 1), 5, 5, "layer_support"),
        ((48, 3, 1, 0, None), 5, 5, None),
        ((40, 3, 1, 0, None), 4, 5, "cubic_order"),
        ((22, 3, 1, 0, None), 3, 4, "cubic_order"),
    ],
)
def test_formula(args, old, new, name):
    """Проверяет отключение, точность области и отказ при подмене вывода."""
    added = rules.RULES.keys() - OLD_RULES
    before, initial = rules.bound(*args, disabled=added)
    after, current = rules.bound(*args)
    assert (before, after) == (old, new)
    task = dict(zip("nkwl", args[:4], strict=True))
    cap = args[4]
    h = args[5] if len(args) > 5 else None
    cache = {}
    for step in initial + current:
        evidence._formula(task, step, h, cap, cache)
    if name is None:
        assert current == initial
        return
    step = next(c for c in current if c["id"] == name)
    assert step not in rules.bound(*args, disabled=[name])[1]
    with pytest.raises(ValueError):
        evidence._formula(task, dict(step, lb=new + 1), h, cap, {})
    if name == "flip_pairs":
        with pytest.raises(ValueError):
            evidence._formula(task, step, None, cap, {})
        with pytest.raises(ValueError):
            evidence._formula(task, step, ((0, 2), (1, 5), (3, 6), (4, 7)), cap, {})
    if name == "link_cycles":
        for other in (None, PRISM):
            with pytest.raises(ValueError):
                evidence._formula(task, step, other, cap, {})
        with pytest.raises(ValueError):
            evidence._formula(task, dict(step, cycles=[6]), h, cap, {})
    if "cap" in step:
        with pytest.raises(ValueError):
            evidence._formula(task, step, h, cap + 1, {})


def test_none_is_not_exhaustion(monkeypatch):
    """Ограниченный поиск не даёт отрицательного сертификата."""
    monkeypatch.setattr(rules.layer_design, "design", lambda _: None)
    lb, cert = rules.bound(6, 3, 4, 1, 2, BIPARTITE)
    assert lb == 3 and all(c["id"] != "link_cycles" for c in cert)


def test_independent_mutations():
    """Обнаруживает испорченные степени, повтор ребра и неверную дальнюю пару."""
    for h in (PRISM[:-1], (*PRISM, PRISM[0]), ((0, 1), (2, 4), (3, 5))):
        with pytest.raises(AssertionError):
            layers(6, 3, 1, 0, h, ())
    with pytest.raises(AssertionError):
        distances(layers(6, 3, 1, 0, PRISM, ()), (0, 1))


def initial_exact(db):
    """Получает первое штатное задание точного перебора после конструкции."""
    ref = archive.remember(db, 6, 3, PRISM, 2)
    t = archive.ensure(db, 1, 6, 3, 4, 1, ref)
    cfg = planner.validate_config(dict(strategy="catalog", engine="exact"))
    job = solver.prepare(db, 1, t, cfg, 100)
    assert job["key"] == "construct"
    solver.commit(db, 1, job, solver.work(job))
    t = archive.task(db, t["id"])
    assert t["proved"] and not t["complete"] and t["graphs"] == 1
    assert audit.audit(db)["trusted_dfs"] == 0
    return solver.prepare(db, 1, t, cfg, 100)


def test_catalog_checkpoint(db):
    """Проверяет ограничения пакета, целостность состояния и совместимость с DFS."""
    job = initial_exact(db)
    native = solver.work(dict(job, nodes=1))
    assert not native["stats"].get("six_catalog") and not native["done"]
    assert six_catalog.batch(dict(job, state=native["state"])) is None
    first = solver.work(dict(job, limit=1))
    assert first["stats"]["six_catalog"] and not first["done"] and len(first["results"]) == 1
    state = first["state"]
    resumed = solver.work(dict(job, state=state, nodes=1))
    assert resumed["stats"]["nodes"] == 1 and resumed["state"] != state
    for damaged in (state[:-1], state + b"\0", state[:-1] + bytes([state[-1] ^ 1])):
        with pytest.raises(ValueError):
            solver.work(dict(job, state=damaged))
    for other in (BIPARTITE, ((1, 3), (2, 5), (0, 4))):
        with pytest.raises(ValueError):
            solver.work(dict(job, state=state, h=other, expected_h=other))
    with pytest.raises(ValueError):
        solver.work(dict(job, state=state, t=dict(job["t"], ub=4)))
    with pytest.raises(ValueError):
        solver.commit(db, 1, job, dict(first, state=b"", done=True))
    assert not archive.task(db, job["t"]["id"])["complete"]


def test_catalog_replay(db):
    """Сравнивает все классы с повторным полным нативным DFS через audit."""
    job = initial_exact(db)
    tid = job["t"]["id"]
    cfg = planner.validate_config(dict(strategy="catalog", engine="exact"))
    seen = set()
    for _ in range(six_catalog.CANDIDATES):
        out = solver.work(job)
        assert out["stats"]["six_catalog"] and out["stats"]["nodes"] > 0
        assert len(out["results"]) <= job["limit"]
        for h, e, d, _ in out["results"]:
            assert h == PRISM and d == 3 and e not in seen
            seen.add(e)
        solver.commit(db, 1, job, out)
        t = archive.task(db, tid)
        assert t["proved"] and bool(t["complete"]) == out["done"]
        if out["done"]:
            break
        job = solver.prepare(db, 1, t, cfg, 100)
        assert job["state"] == out["state"]
    assert t["complete"] and t["graphs"] == len(seen) == 885
    proof = next(c for c in json.loads(t["cert"]) if c["id"] == "exhaustion")
    assert proof["nodes"] == 3456 and proof["target"] == 3
    report = audit.audit(db, tid, replay=True)
    assert report["graphs"] == 885 and report["states"] == 0 and report["trusted_dfs"] == 1


@pytest.mark.parametrize("w,accepted", [(7, 0), (8, 1)])
def test_support_boundary(w, accepted):
    """Перебирает матрицы кратностей без отсечений по расстояниям."""
    expected = support(4, w)
    assert expected["accepted"] == accepted
    assert bool(support(4, w, True)["accepted"]) == bool(accepted)
    assert bool(expected["winners"]) == (rules.bound(4, 3, w, 1, 1)[0] <= 4)


def test_near_capacity_cap_and_reference():
    """Проверка H может сузить область без подмены cap, указанного в формуле."""
    h = [(v, (v + step) % 20) for v in range(20) for step in (2, 3, 7)]
    assert len(distances(layers(20, 8, 1, 0, h, ()))) == 2
    task = dict(n=20, k=8, w=6, l=1)
    lb, cert = rules.bound(**task, cap=3, h=h)
    step = next(c for c in cert if c["id"] == "near_capacity")
    assert lb == 4 and step["cap"] == 3
    evidence._formula(task, step, h, 3, {})
    with pytest.raises(ValueError):
        evidence._formula(task, step, None, 3, {})


def test_moore_exception_has_a_witness():
    """Поднимает граф Хоффмана — Синглтона до 50 полных слоёв диаметра пять."""
    import networkx as nx

    support_graph = nx.hoffman_singleton_graph()
    n, w = 7, 50
    cursor = [n * a for a in range(w)]
    external = []
    for a, b in support_graph.edges:
        external.append((cursor[a], cursor[b]))
        cursor[a] += 1
        cursor[b] += 1
    h = [(i, j) for i in range(n) for j in range(i + 2, n) if j - i != n - 1]
    adj = layers(n, n - 1, w, 1, h, external)
    assert len(distances(adj)) == rules.bound(n, n - 1, w, 1, 1)[0] == 5
