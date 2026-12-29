"""Контроль фиксированного плана и регрессий в парной проверке GRE."""

from collections import Counter

import pytest

from research import compare_next as check


def test_sampling():
    cases = list(check.holdout(set()))
    assert Counter(row[0] for row in cases) == {name: 64 for name in check.GROUPS}
    assert len({case[1:] for case in cases}) == len(cases)
    near = 0
    for family, n, k, w, l in cases:
        assert 33 <= n <= 96 and 3 <= k <= n - 2
        assert n * w <= 512 and n * k % 2 == n * w * l % 2 == 0
        if family == "two":
            assert (w, l) == (2, 1) and k >= n // 2
            near += k - n // 2 <= 2
        elif family == "matching":
            assert 3 <= w <= 12 and l == 1
        elif family == "three":
            assert (w, l) == (3, 2) and abs(n - 2 * k) <= 5
        elif family == "boundary":
            assert w >= 4 and l == w - 1 and n == 2 * k + w - 1
        else:
            assert w >= 3 and 2 <= l <= 2 * w and (w, l) != (3, 2)
            assert l != w - 1 or n != 2 * k + w - 1
    assert near == 32
    excluded = {cases[i][1:] for i in range(0, 320, 64)}
    assert not excluded.intersection(row[1:] for row in check.holdout(excluded))


def test_history(tmp_path):
    (tmp_path / "atlas.csv").write_text("n,k,w,l\n4,3,1,0\n")
    (tmp_path / "arch.csv").write_text("\ufeffN,K,W,L\n4,3,,\n4,3,2,1\n")
    (tmp_path / "other.csv").write_text("n,k\n6,4\n")
    assert check.old_cases(tmp_path) == {(4, 3, 1, 0), (4, 3, 2, 1)}


def test_closed_fixed_does_not_close_joint(tmp_path):
    from engine import archive
    from research import benchmark_layers

    with archive.writer(tmp_path) as db:
        row = check.measure(db, benchmark_layers, "boundary", 34, 14, 7, 6)
    assert row["closed_parents"] == 1
    assert not row["final_proved"] and not row["steps"]
    assert (row["lb"], row["final_ub"]) == (2, 3)


def test_paired_regression():
    row = dict(family="two", n=38, k=19, w=2, l=1, seed=1, cap=2, final_ub=2, lb=2, provisional=0)
    good = dict(row, proved=1, final_proved=1, steps=0)
    bad = dict(row, proved=0, final_proved=0, steps=1000, final_ub=3)
    stats = check.compare([good, bad], [bad, good])["two"]
    assert stats["proved"] == [1, 1]
    assert stats["proved_lost"] == stats["proved_gained"] == 1
    assert stats["final_proved_lost"] == stats["final_proved_gained"] == 1
    for diff in ({"seed": 2}, {"n": 40}, {"lb": 3}, {"cap": 3}):
        with pytest.raises(ValueError):
            check.compare([good], [bad | diff])
    with pytest.raises(ValueError):
        check.compare([good], [])
    assert check.compare([good], [bad | {"provisional": 1, "cap": 3}])["two"]["provisional"] == [0, 1]
