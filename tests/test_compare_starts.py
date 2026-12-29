"""Контроль выборки и парных измерений автоматических стартов P."""

import csv
from collections import Counter

import pytest

from engine import _native
from research import compare_starts as protocol


def test_fixed_sample():
    sample = protocol.cases()
    assert len(sample) == 1251
    assert Counter(sample.values()) == {
        "small": 929,
        "small+fields": 11,
        "fields": 34,
        "big": 266,
        "four": 11,
    }
    assert all(3 <= k < n <= 4096 and n * k % 2 == 0 for n, k in sample)
    data = "".join(f"{n},{k}\n" for n, k in sample)
    assert (
        protocol.speed.digest(data.encode())
        == "41b450592285d77287a66d18079c4961be91e7242147a945dd1ba4dfb58094cd"
    )


def test_repeated_pairs(tmp_path, monkeypatch):
    def invoke(mode, *args):
        method = protocol.measure if mode == "measure" else protocol.continuation
        return method(_native, *args)

    monkeypatch.setattr(protocol, "RESUME", [(24, 5)])
    stats = protocol.compare(dict(base=invoke, candidate=invoke), {(24, 5): "small"}, 2, tmp_path)
    assert stats == dict(
        cases=1,
        transitions={"2->2": 1},
        changed_ties=0,
        regressions=0,
        checkpoints=3,
        resume_failures=0,
        explicit_changes=0,
    )
    with (tmp_path / "raw.csv").open() as f:
        rows = list(csv.DictReader(f))
    assert [r["version"] for r in rows] == ["base", "candidate", "candidate", "base"]
    assert {r["steps"] for r in rows} == {"0"}
    assert len({r["state"] for r in rows}) == 1


def test_reject_incomplete_or_unstable():
    rows = [
        dict(
            version=v,
            n=20,
            k=5,
            group="small",
            round=i,
            steps=0,
            diameter=2,
            ns=100 * i,
            graph="witness",
            state="checkpoint",
        )
        for v in ("base", "candidate")
        for i in [1, 2]
    ]
    assert protocol.medians(rows, 2)[0]["base_ns"] == 150
    with pytest.raises(ValueError, match="Неполная"):
        protocol.medians(rows[:-1], 2)
    rows[-1]["state"] = "different"
    with pytest.raises(ValueError, match="Нестабильный"):
        protocol.medians(rows, 2)


def test_wrong_zero_budget():
    class Moved:
        @staticmethod
        def search(*args):
            return dict(steps=1)

    with pytest.raises(ValueError, match="нулевого старта"):
        protocol.measure(Moved, 24, 5, True)
