"""Возобновление расчёта на фиксированном H с сертификатом прежней версии."""

import json
import sqlite3
from contextlib import closing
from itertools import combinations
from unittest.mock import patch

import pytest

from engine import archive, audit, rules, solver


def _example(n, k, w, l):
    """Задаёт явный свидетель с правильным основанием и уже оптимальным диаметром."""
    if w == 2:
        # K17,17 с чётной и нечётной долями.
        steps = range(1, n, 2)
    elif w == 5:
        steps = (1, 2, 4, 5, 8, 13)
    else:
        # K18 без рёбер циклического расстояния два.
        steps = (1, 3, 4, 5, 6, 7, 8, 9)
    chords = [
        (u, v) for u, v in combinations(range(n), 2) if 1 < v - u < n - 1 and min(v - u, n - v + u) in steps
    ]
    if l == w - 1:
        edges = [(i * n + x, j * n + x) for i, j in combinations(range(w), 2) for x in range(n)]
    else:
        # Внешнее паросочетание на поддержке K13,13 с повторениями.
        m = w // 2
        edges = [(i * n + x, (m + (i + x) % m) * n + x) for i in range(m) for x in range(n)]
    return solver.verified(n, k, w, l, chords, edges)


@pytest.mark.parametrize(
    "rule,n,k,w,l,goal",
    [
        ("prism_pack", 34, 17, 2, 1, 3),
        ("tight_fixed", 26, 11, 5, 4, 3),
        ("support_deficit", 18, 15, 26, 1, 5),
    ],
)
def test_resume_fixed_bound(rule, n, k, w, l, goal):
    cfg = dict(engine="auto", strategy="proof", batch=64, seed=20261229, steps=1, nodes=1)
    with closing(sqlite3.connect(":memory:")) as db:
        db.row_factory = sqlite3.Row
        db.execute("PRAGMA foreign_keys=ON")
        db.executescript(archive.SCHEMA)
        db.execute("INSERT INTO sessions(id,started,status) VALUES(1,'test','running')")
        example = _example(n, k, w, l)
        h, edges, d, _ = example
        assert d == goal
        ref = archive.remember(db, n, k, h, 2)

        def previous(*args, **kwargs):
            return rules.bound(*args, **kwargs, disabled=(rule,))

        # Сохраняем подлинный сертификат, не подменяя поля реестра вручную.
        with patch.object(archive, "bound", previous):
            task = archive.ensure(db, 1, n, k, w, l, ref)
            archive.publish(db, 1, task, [example], "Конструкция", 0, {})
        old = archive.task(db, task["id"])
        assert old["lb"] == goal - 1 and old["ub"] == goal and not old["proved"]
        assert rules.bound(n, k, w, l, 2, h)[0] == goal

        job = solver.prepare(db, 1, old, cfg, 1)
        if job is not None:
            solver.commit(db, 1, job, solver.work(job))

        new = archive.task(db, task["id"])
        assert new["proved"] and new["lb"] == new["ub"] == goal
        assert not new["complete"] and new["ref"] == ref
        assert any(entry["id"] == rule for entry in json.loads(new["cert"]))
        assert archive.wheel(db, ref) == (h, 2)
        assert archive.graph(db, new["id"])["external"] == edges
        audit.audit(db)
