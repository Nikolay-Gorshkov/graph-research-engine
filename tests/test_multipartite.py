"""Проверка точного порога на полных равнодольных основаниях."""

from itertools import combinations

import pytest

from engine import _native, archive, audit, codec, multipartite, rules, solver, verify


def _chords(n, q):
    return tuple((u, v) for u, v in combinations(range(n), 2) if 1 < v - u < n - 1 and (u - v) % q)


def _check(q, m):
    n = q * m
    k = n - m
    h = _chords(n, q)
    groups = multipartite.parts(verify.rebuild(n, k, 1, 0, h), k)
    assert len(groups) == q
    e = multipartite.construct(groups)
    d = 2 if m <= 2 * q else 3
    verify.rebuild(n, k, 3, 2, h, e)
    assert _native.diameter(3 * n, codec.all_edges(n, 3, h, e)) == d
    lb, cert = rules.bound(n, k, 3, 2, cap=2, h=h)
    assert lb == d
    assert any(step["id"] == "multipartite_three" for step in cert) == (d == 3)
    assert rules.bound(n, k, 3, 2, cap=2, h=h, disabled=("multipartite_three", "color_obstruction"))[0] == 2
    assert rules.bound(n, k, 3, 2, cap=2)[0] == 2


@pytest.mark.parametrize("q", range(2, 8))
def test_parts(q):
    for m in range(2, 2 * q + 3):
        if (q - 1) * m >= 3:
            _check(q, m)


@pytest.mark.parametrize(("q", "m"), [(2, 3), (2, 4), (2, 5), (3, 7), (4, 7), (4, 8), (4, 9)])
def test_fixed_solver(tmp_path, q, m):
    n = q * m
    k = n - m
    cfg = dict(engine="auto", strategy="proof", batch=64, seed=20261229)
    with archive.writer(tmp_path) as db, db:
        db.execute("INSERT INTO sessions(id,started,status) VALUES(1,'test','running')")
        h, _, d, _ = solver.verified(n, k, 1, 0, _chords(n, q), ())
        ref = archive.remember(db, n, k, h, d)
        t = archive.ensure(db, 1, n, k, 3, 2, ref)
        job = solver.prepare(db, 1, t, cfg, 0)
        assert job["h"] == h
        solver.commit(db, 1, job, solver.work(job))
        r = archive.task(db, t["id"])
        assert r["proved"] and r["lb"] == r["ub"] == 2 + int(m > 2 * q)
        audit.audit(db)


def test_wrong_graph():
    # Изменяем две пары хорд без изменения степеней и гамильтонова цикла.
    h = set(_chords(10, 2))
    h -= {(0, 3), (2, 5)}
    h |= {(0, 2), (3, 5)}
    adj = verify.rebuild(10, 5, 1, 0, h)
    assert multipartite.parts(adj, 5) is None
    assert not any(s["id"] == "multipartite_three" for s in rules.bound(10, 5, 3, 2, h=h)[1])


if __name__ == "__main__":
    for q in range(2, 15):
        for m in range(2, 2 * q + 4):
            if (q - 1) * m >= 3:
                _check(q, m)
