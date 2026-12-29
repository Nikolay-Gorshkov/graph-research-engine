"""Циклический подъём с проверкой на полном графе."""

import json
import sys

import pytest

from engine import __main__, _native, archive, audit, rules, solver, verify, voltage


def test_six_layers(tmp_path):
    h, e = voltage.example()
    assert verify.check(14, 4, 1, 0, h)["diameter"] == 2
    assert verify.check(14, 4, 6, 2, h, e)["distances"] == {1: 252, 2: 1110, 3: 2124}
    assert rules.bound(14, 4, 6, 2, cap=2)[0] == 3
    cfg = dict(engine="auto", strategy="proof", batch=64, seed=20261229)
    with archive.writer(tmp_path) as db, db:
        db.execute("INSERT INTO sessions(id,started,status) VALUES(1,'test','running')")
        p = archive.ensure(db, 1, 14, 4)
        start = solver.prepare(db, 1, p, cfg, 0)
        solver.commit(db, 1, start, solver.work(start))
        q = archive.ensure(db, 1, 14, 4, 6, 2, parent=p["id"])
        job = solver.prepare(db, 1, q, cfg, 0)
        out = solver.work(job)
        assert out["stats"]["construction"] == "voltage"
        solver.commit(db, 1, job, out)
        t = archive.task(db, q["id"])
        assert t["proved"] and t["lb"] == t["ub"] == 3
        audit.audit(db)
    other = [(i, (i + 2) % 14) for i in range(14)]
    assert solver._voltage_edges(14, 6, other) is None


@pytest.mark.parametrize(("n", "k", "w", "target"), [(10, 4, 5, 3), (8, 4, 3, 2), (12, 5, 6, 3)])
def test_voltage(n, k, w, target):
    r = voltage.search(n, k, w, target, 15000, 0)
    assert r["status"] == "FOUND" and r["diameter"] <= target
    assert r == voltage.search(n, k, w, target, 15000, 0, r["chords"])
    assert voltage.search(n, k, w, target, 0, 0)["status"] == "UNKNOWN"
    edges = set(r["external"])
    assert len(edges) == n * w
    for u, v in edges:
        assert tuple(sorted(((u + n) % (n * w), (v + n) % (n * w)))) in edges


def test_bounds():
    h = [(i, (i + 2) % 16) for i in range(16)]
    assert not _native.voltage(16, 4, 8, h, 3, 0, 0)
    for args in [
        (16, 4, 9, h, 3, 1, 0),
        (16, 4, 8, [], 3, 1, 0),
        (16, 4, 8, h, 4, 1, 0),
        (16, 4, 8, h, 3, -1, 0),
    ]:
        with pytest.raises(ValueError):
            _native.voltage(*args)


def test_command(monkeypatch, capsys):
    monkeypatch.setattr(sys, "argv", ["gre", "voltage", "10", "4", "5", "--steps", "1000"])
    __main__.main()
    assert json.loads(capsys.readouterr().out)["status"] == "FOUND"


def test_sixteen_example():
    h, e = voltage.example(16)
    assert verify.check(16, 5, 1, 0, h)["diameter"] == 2
    assert verify.check(16, 5, 6, 2, h, e)["distances"] == {1: 336, 2: 1536, 3: 2688}
    assert rules.bound(16, 5, 6, 2, cap=2)[0] == 3


@pytest.mark.parametrize(
    ("n", "k", "seed", "flip"),
    [
        (12, 4, 0, (0, 1, 2, 3, 4, 5, 9, 10, 11, 6, 7, 8)),
        (14, 4, 2, (0, 13, 12, 8, 4, 5, 6, 7, 3, 11, 10, 9, 2, 1)),
        (16, 5, 1, (0, 15, 14, 13, 12, 11, 10, 9, 8, 7, 6, 5, 4, 3, 2, 1)),
    ],
)
def test_involution(n, k, seed, flip):
    """На полном графе проверяем обе симметрии и все расстояния независимо от C++."""
    result = voltage.search(n, k, 6, 3, 100000, seed)
    assert result["status"] == "FOUND" and result["diameter"] == 3
    h, e = result["chords"], result["external"]
    graph = verify.rebuild(n, k, 6, 2, h, e)
    assert verify.metrics(graph)["diameter"] == 3
    assert _native.voltage(n, k, 6, list(reversed(h)), 3, 100000, seed) == e

    def image(x):
        return n * (x // n) + flip[x % n]

    for i, neighbors in enumerate(graph):
        assert image(image(i)) == i
        assert {image(j) for j in neighbors} == graph[image(i)]
        assert {(j + n) % (6 * n) for j in neighbors} == graph[(i + n) % (6 * n)]


def test_voltage_budget():
    """Обрезание траектории не меняет момент первого успеха, включая перезапуски."""
    h, _ = voltage.example()
    first = 76779
    assert not _native.voltage(14, 4, 6, h, 3, first - 1, 2)
    e = _native.voltage(14, 4, 6, h, 3, first, 2)
    assert e and e == _native.voltage(14, 4, 6, h, 3, first * 2, 2)
    assert verify.check(14, 4, 6, 2, h, e)["diameter"] == 3


@pytest.mark.parametrize(("n", "k", "w"), [(4, 3, 32), (16, 4, 8), (42, 4, 3)])
def test_voltage_extremes(n, k, w):
    """Границы массивов и отрицательный контроль по оценке Мура."""
    assert n * w > 1 + (k + 2) ** 2
    for target in (2, 3):
        result = voltage.search(n, k, w, target, 5000, 2**64 - 1)
        if target == 2:
            assert result["status"] == "UNKNOWN"
        elif result["status"] == "FOUND":
            assert verify.check(n, k, w, 2, result["chords"], result["external"])["diameter"] <= target
