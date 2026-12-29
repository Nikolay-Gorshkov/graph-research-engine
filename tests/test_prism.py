"""Два слоя. Независимые проверки степеней, укладки и достижимости."""

from itertools import combinations, permutations

import pytest

from engine import _native, archive, audit, codec, prism, rules, solver, verify


def check_packing(n, k):
    d = n - 1 - k
    rows, p, cycle = prism._packing(n, d)
    assert sorted(p) == list(range(n))
    if cycle:
        assert sorted(cycle) == list(range(n))
        assert not any(rows[cycle[i]] >> cycle[i - 1] & 1 for i in range(n))
    for u, row in enumerate(rows):
        assert row.bit_count() == d and not row >> u & 1
        for v in prism._bits(row):
            assert rows[v] >> u & 1
            assert not (rows[p[u]] >> p[v] & 1)


def sweep(last):
    count = 0
    for n in range(5, last + 1):
        for k in range(max(n // 2, 3), n - 1):
            if n * k % 2:
                continue
            check_packing(n, k)
            h, e = prism.candidate(n, k)
            verify.rebuild(n, k, 1, 0, h)
            assert _native.diameter(2 * n, codec.all_edges(n, 2, h, e)) == 2
            count += 1
    return count


def test_all_small_prisms():
    assert sweep(44) > 200


@pytest.mark.parametrize(
    ("n", "k"), [(6, 3), (7, 4), (8, 4), (9, 4), (10, 6), (11, 6), (18, 9), (18, 12), (21, 10), (33, 16)]
)
def test_extension(n, k):
    for l in {1, 2, 3, n - 1, n}:
        h, e = prism.candidate(n, k, l)
        verify.check(n, k, 1, 0, h, expected=2)
        verify.check(n, k, 2, l, h, e, expected=2)
    assert prism.candidate(n, k, 0) is None
    assert prism.candidate(n, k, n + 1) is None
    assert prism.candidate(2 * k + 2, k) is None
    assert rules.bound(2 * k + 2, k, 2, 1)[0] >= 3


@pytest.mark.parametrize("n", range(5, 9))
def test_fixed_by_enumeration(n):
    # Полный перебор циркулянтов с выделенным циклом и всех разметок малого порядка.
    for mask in range(1 << (n // 2 - 1)):
        steps = {1} | {s for s in range(2, n // 2 + 1) if mask >> (s - 2) & 1}
        adj = [{(i + sign * s) % n for sign in (-1, 1) for s in steps} for i in range(n)]
        k = len(adj[0])
        if k < 3 or k == n - 1:
            continue

        def compatible(p):
            return all(j in adj[i] or p[j] in adj[p[i]] for i, j in combinations(range(n), 2))

        expected = any(map(compatible, permutations(range(n))))
        found = prism.fixed(adj)
        assert bool(found) == expected
        if found:
            assert compatible(found)
        h = tuple((u, v) for u, v in combinations(range(n), 2) if v in adj[u] and 1 < v - u < n - 1)
        if n <= 2 * k + 1:
            assert rules.bound(n, k, 2, 1, h=h, cap=2)[0] == (2 if expected else 3)


def test_same_parameters_different_h():
    # K4,4 не допускает укладки двух независимых четвёрок в клики.
    h = tuple((i, j) for i, j in combinations(range(8), 2) if (j - i) in (3, 5))
    assert rules.bound(8, 4, 2, 1, cap=2)[0] == 2
    assert rules.bound(8, 4, 2, 1, cap=2, h=h)[0] == 3
    assert rules.bound(8, 4, 2, 1, cap=2, h=h, disabled=("prism_pack",))[0] == 2
    e = solver._prism_edges(8, 4, 1, h)
    verify.check(8, 4, 2, 1, h, e, expected=3)


@pytest.mark.parametrize(
    ("n", "k", "w", "l", "diameter"),
    [
        (6, 3, 2, 1, 2),
        (7, 4, 2, 1, 2),
        (14, 7, 2, 1, 2),
        (25, 12, 2, 1, 2),
        (17, 12, 2, 4, 2),
        (16, 5, 6, 2, 3),
        (12, 5, 4, 3, 2),
        (14, 6, 3, 3, 2),
        (18, 5, 9, 8, 2),
        (12, 4, 5, 4, 3),
        (18, 7, 5, 4, 2),
        (12, 9, 14, 1, 4),
        (10, 4, 2, 2, 2),
        (32, 10, 2, 2, 2),
        (48, 12, 4, 9, 2),
        (13, 4, 25, 24, 2),
        (74, 19, 2, 2, 2),
        (56, 9, 3, 8, 2),
    ],
)
def test_integrated(tmp_path, n, k, w, l, diameter):
    cfg = dict(engine="auto", strategy="proof", batch=64, seed=20261229)
    with archive.writer(tmp_path) as db, db:
        db.execute("INSERT INTO sessions(id,started,status) VALUES(1,'test','running')")
        p = archive.ensure(db, 1, n, k)
        job = solver.prepare(db, 1, p, cfg, 0)
        solver.commit(db, 1, job, solver.work(job))
        q = archive.ensure(db, 1, n, k, w, l, parent=p["id"])
        job = solver.prepare(db, 1, q, cfg, 0)
        solver.commit(db, 1, job, solver.work(job))
        t = archive.task(db, q["id"])
        assert t["proved"] and t["lb"] == t["ub"] == diameter
        audit.audit(db)


if __name__ == "__main__":
    print(sweep(128))
