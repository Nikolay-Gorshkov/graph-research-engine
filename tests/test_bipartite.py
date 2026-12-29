"""Проверка точного порога на фиксированном H и его отличия от минимума Q."""

from itertools import combinations

import pytest

from engine import _native, archive, audit, bipartite, codec, rules, solver, verify


def chords(m):
    return tuple((i, j) for i, j in combinations(range(2 * m), 2) if 1 < j - i < 2 * m - 1 and (j - i) % 2)


@pytest.mark.parametrize("w", range(2, 14))
def test_degrees(w):
    d = w - 1
    for m in {3, 4, 5, 8, 9, 2 * d, 2 * d + 1} - {2}:
        n = 2 * m
        h = chords(m)
        for l in {d, d + 1, 2 * d - 1, 2 * d, 3 * d + 1, n * d - 1, n * d}:
            e = bipartite.construct(m, w, l)
            if w == 6 and l == 5 and m == 9 and e is None:
                assert not bipartite.impossible(m, w, l)
                continue
            if (l == d and w % 4 >= 2 and m > 2 * d) or (w, m, l) == (6, 10, 5):
                assert e is None
                continue
            assert e is not None, (m, w, l)
            verify.rebuild(n, m, w, l, h, e)
            assert _native.diameter(n * w, codec.all_edges(n, w, h, e)) == 2


@pytest.mark.parametrize(
    ("m", "w", "l", "diameter"),
    [
        (13, 6, 6, 2),
        (13, 7, 6, 3),
        (12, 7, 6, 2),
        (13, 7, 7, 2),
        (13, 5, 4, 2),
        (8, 6, 5, 2),
        (11, 6, 5, 3),
        (10, 6, 5, 3),
        (21, 2, 1, 3),
        (21, 2, 2, 2),
        (21, 3, 3, 2),
        (17, 10, 9, 2),
        (21, 11, 10, 3),
    ],
)
def test_fixed_and_joint(tmp_path, m, w, l, diameter):
    n = 2 * m
    h = chords(m)
    with archive.writer(tmp_path) as db, db:
        db.execute("INSERT INTO sessions(id,started,status) VALUES(1,'test','running')")
        ref = archive.remember(db, n, m, h, 2)
        r = archive.ensure(db, 1, n, m, w, l, ref)
        job = solver.prepare(db, 1, r, dict(engine="auto", strategy="proof", batch=64, seed=1), 0)
        solver.commit(db, 1, job, solver.work(job))
        r = archive.task(db, r["id"])
        assert r["proved"] and r["lb"] == r["ub"] == diameter
        assert archive.graph(db, r["id"])["chords"] == h
        audit.audit(db)
    fixed = solver.construct(n, m, w, l, fixed_bipartite=True, include_edges=True)
    assert fixed["chords"] == h
    assert fixed["scope"] == "R" and fixed["proved"] and fixed["diameter"] == diameter
    joint = solver.construct(n, m, w, l)
    assert joint["proved"] and joint["diameter"] == 2


def test_reject_false_base():
    m, w, l = 13, 7, 6
    h = set(chords(m))
    h -= {(0, 3), (2, 5)}
    h |= {(0, 2), (3, 5)}
    assert not bipartite.is_base(2 * m, m, h)
    assert rules.bound(2 * m, m, w, l, 2, iter(h))[0] == 2
    assert rules.bound(2 * m, m, w, l, 2, chords(m))[0] == 3
    assert rules.bound(2 * m, m, w, l, 2, chords(m), disabled=("bipartite_layers",))[0] == 2


def test_sparse_rule():
    assert rules.bound(7, 6, 4, 2, 1, disabled=("missing_layers",))[0] == 2
    assert rules.bound(7, 6, 4, 2, 1)[0] == 3
    assert rules.bound(6, 5, 4, 2, 1)[0] == 2
    assert solver.construct(7, 6, 4, 2)["proved"]
    # При меньших N противонаправленные пропуски могут иметь общего посредника.
    graph = solver.construct(5, 4, 6, 4)
    assert graph["proved"] and graph["diameter"] == 2


def test_unknown_does_not_close_fixed():
    r = solver.construct(18, 9, 6, 5, fixed_bipartite=True)
    assert not r["proved"] and (r["lower_bound"], r["diameter"]) == (2, 3)
    with pytest.raises(ValueError, match="N=2K"):
        solver.construct(18, 8, 6, 5, fixed_bipartite=True)
