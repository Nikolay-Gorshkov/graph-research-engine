"""Проверки независимого обхода, порядка опытов и трактовки результатов."""

import subprocess
from collections import Counter

import pytest

from engine import archive, audit, planner, solver
from research import compare_speed as speed


def test_independent_graph_checks():
    h = [(0, 2), (1, 3)]
    e = [(x, x + 4) for x in range(4)]
    assert speed.verify_graph(4, 3, 1, 0, h, ()) == 1
    assert speed.verify_graph(4, 3, 2, 1, h, e) == 2
    for wrong in (e[:-1], [*e, (5, 1)], [(1, 2)], [(4, 8)]):
        with pytest.raises(ValueError):
            speed.verify_graph(4, 3, 2, 1, h, wrong)
    with pytest.raises(ValueError):
        speed.verify_graph(4, 3, 2, 1, h[:1], e)
    with pytest.raises(ValueError, match="Несвязный"):
        speed.verify_graph(4, 3, 4, 1, h, e + [(u + 8, v + 8) for u, v in e])
    with pytest.raises(ValueError):
        speed.witness((4, 3, 2, 1), h, e, 1, 3)


def test_separate_proofs_and_unknown():
    assert speed.status(2, 2, True, True) == "MINIMUM"
    assert speed.status(2, 3, False, True) == "UPPER"
    assert speed.status(2, 2, False, False) == "PROVISIONAL"
    for args in [(3, 2, False, True), (2, 3, True, True), (2, 2, True, False)]:
        with pytest.raises(ValueError):
            speed.status(*args)

    class Missing:
        @staticmethod
        def construct(n, k, w, l, include_edges):
            return dict(n=n, k=k, w=w, l=l, status="unknown", proved=False)

    missing = speed.direct(speed.CASES["unknown"], Missing)
    assert missing["status"] == "UNKNOWN" and "ub" not in missing


def test_balanced_pairs_and_scope():
    plan = list(speed.schedule(list(speed.CASES), 4))
    first = Counter()
    for a, b in zip(plan[::2], plan[1::2], strict=True):
        assert a[:3] == b[:3] and a[3] == 1 and b[3] == 2 and a[4] != b[4]
        name, mode, _, _, version = a
        first[name, mode, version] += 1
        if mode == "start":
            case = speed.CASES[name]
            assert case[2] <= 12
            planner.validate_config(
                dict(speed.CFG, stage="both", **dict(zip("nkwl", map(str, case), strict=True)))
            )
        else:
            assert mode == "construct"
    assert set(first.values()) == {2}
    assert {row[1] for row in speed.schedule(["stress"], 2, True)} == {"internal"}


def test_real_start(tmp_path):
    result = speed.start(speed.CASES["parent"], solver, archive, audit, tmp_path)
    assert result["status"] == "MINIMUM"
    assert result["p_ub"] >= result["cap"] == result["ub"] == 2
    for phase in ("p", "q"):
        assert result[phase + "_ns"] == sum(
            result[f"{phase}_{part}_ns"] for part in ("prepare", "work", "commit")
        )
    assert result["ns"] >= result["p_ns"] + result["q_ns"]
    pair = [dict(result, version=v, mode="start", name="parent") for v in ("base", "candidate")]
    (stats,) = speed.summarize(pair)
    assert stats["ratio"] == stats["p_ratio"] == stats["q_ratio"] == 1
    pair[1].update(p_ub=3, p_lb=1, p_proved=False)
    pair[0].update(p_ub=2, p_lb=2, p_proved=True)
    assert "ratio" not in speed.summarize(pair)[0]


def test_medians_with_limits_and_changed_results():
    def row(ver, ns):
        return dict(
            version=ver,
            name="tiny",
            mode="construct",
            status="MINIMUM",
            cap=2,
            lb=2,
            ub=2,
            ns=ns,
            graph="x",
        )

    batch = [row("base", n) for n in [2, 4, 12]] + [row("candidate", n) for n in [2, 2, 2]]
    (stats,) = speed.summarize(batch)
    assert stats["ratio"] == 2 and stats["base_mad_ns"] == 2
    for state in ("UNKNOWN", "TIMEOUT"):
        changed = [dict(x, status=state) if x["version"] == "candidate" else x for x in batch]
        assert "ratio" not in speed.summarize(changed)[0]
    with pytest.raises(ValueError):
        speed.summarize(batch[:-1])
    with pytest.raises(ValueError):
        speed.summarize([*batch[:-1], dict(batch[-1], ub=4)])
    with pytest.raises(ValueError):
        speed.summarize([batch[0], dict(batch[-1], lb=3, ub=3)])


def test_timeout_not_a_diameter(monkeypatch, tmp_path):
    def fail(*args, **kwargs):
        raise subprocess.TimeoutExpired("worker", 2, output=b"ready\n")

    monkeypatch.setattr(subprocess, "run", fail)
    assert speed.trial(tmp_path, {}, "stress", "internal", 2) == {"status": "TIMEOUT"}
