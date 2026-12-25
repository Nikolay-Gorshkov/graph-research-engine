"""Проверка жизненного цикла сессий и восстановления после остановки."""

import json
import sqlite3
import subprocess
import sys
import time
from contextlib import closing

import pytest

from engine import archive, audit, export, planner, solver, verify
from engine.control import Controller


def until(fn, timeout=5):
    """Ждёт выполнения проверяемого условия в пределах тайм-аута.

    @param fn Условие завершения ожидания.
    @param timeout Максимальное время ожидания в секундах.
    """
    t = time.monotonic() + timeout
    while time.monotonic() < t:
        if fn():
            return
        time.sleep(0.015)
    raise AssertionError("Истекло ожидание события")


def execute(root, **cfg):
    """Запускает сессию с тестовыми настройками и возвращает её снимок.

    @param root Каталог реестра и отчётов.
    @param cfg Проверенные параметры сессии.
    """
    c = Controller(root)
    try:
        c.start(dict(mode="target", n=6, k=3, w=2, l=1, seconds=4, threads=2, strategy="catalog") | cfg)
        assert c.wait(8) in ("stopped", "completed"), c.message
        return c.snapshot()
    finally:
        c.close()


def test_lifecycle(tmp_path):
    """Проверяет запуск, приостановку, продолжение и завершение сессии.

    @param tmp_path Временный каталог теста.
    """
    c = Controller(tmp_path)
    try:
        c.start(dict(n=13, k=6, stage="wheel", threads=2, seconds=4, strategy="catalog", batch=8))
        until(lambda: c.snapshot()["total"]["graphs"] > 3)
        with pytest.raises(RuntimeError):
            Controller(tmp_path)
        c.control("pause")
        until(lambda: c.status == "paused")
        before = c.elapsed
        c.control("save")
        c.control("extend", seconds=0.25)
        c.control("update", strategy="catalog", threads=1, checkpoint=0.1, refresh=0.2)
        time.sleep(0.16)
        assert abs(before - c.elapsed) < 0.01
        c.control("resume")
        until(lambda: c.status == "running")
        c.control("stop")
        assert c.wait(3) == "stopped"
        saved = c.snapshot()
        assert saved["config"]["seconds"] == 4.25
        assert saved["config"]["threads"] == 1
        assert (tmp_path / "reports/1.json").exists()
    finally:
        c.close()
    c = Controller(tmp_path)
    try:
        c.control("resume")
        until(lambda: c.snapshot()["total"]["graphs"] > saved["total"]["graphs"])
    finally:
        c.close()
    with closing(archive.connect(tmp_path)) as db:
        assert audit.audit(db)["graphs"] > 3
        assert db.execute("SELECT count(*) FROM sessions").fetchone()[0] == 1


def test_unexpected_exit(tmp_path):
    """Проверяет восстановление после внезапного завершения процесса.

    @param tmp_path Временный каталог теста.
    """
    # Принудительно прерывается только собственный тестовый процесс.
    proc = subprocess.Popen(
        [
            sys.executable,
            "-m",
            "engine",
            "--root",
            str(tmp_path),
            "run",
            "--stage",
            "wheel",
            "--n",
            "14",
            "--k",
            "6",
            "--threads",
            "3",
            "--batch",
            "8",
            "--seconds",
            "5",
            "--strategy",
            "catalog",
        ],
        stdout=subprocess.PIPE,
        text=True,
    )

    def has_state():
        """Определяет наличие сохранённого состояния поиска."""
        try:
            with closing(archive.connect(tmp_path)) as db:
                return db.execute("SELECT count(*) FROM checkpoints").fetchone()[0] > 0
        except sqlite3.Error:
            return False

    try:
        until(has_state)
        assert proc.poll() is None
        proc.kill()
        proc.wait(timeout=5)
    finally:
        if proc.poll() is None:
            proc.terminate()
            proc.wait(timeout=5)
    c = Controller(tmp_path)
    assert c.status == "interrupted"
    with closing(archive.connect(tmp_path)) as db:
        saved = audit.audit(db)
        assert saved["states"] > 0
    try:
        c.control("resume")
        until(lambda: c.snapshot()["total"]["graphs"] > saved["graphs"])
    finally:
        c.close()
    with closing(archive.connect(tmp_path)) as db:
        assert audit.audit(db)["graphs"] > saved["graphs"]


def test_implicit_repeat(tmp_path):
    """Сверяет повторный запуск на неявном каталоге.

    @param tmp_path Временный каталог теста.
    """
    s = execute(tmp_path, n=16, k=15)
    assert s["total"]["graphs"] == 2
    assert s["total"]["classes"] == str(10461418047368 + 1)
    assert s["total"]["complete"] == 2
    r = execute(tmp_path, n=16, k=15)
    assert r["delta"]["tasks"] == r["delta"]["proved"] == r["delta"]["graphs"] == 0
    assert int(r["delta"]["classes"]) == 0
    with closing(archive.connect(tmp_path)) as db:
        check = audit.audit(db)
        assert check["implicit"] == 1
        q = archive.list_tasks(db, dict(kind="Q"))["rows"][0]
        record = archive.graph(db, q["id"], 10461418047367)
        assert verify.verify_record(record)["diameter"] == 2
    snap = json.loads((tmp_path / "reports/2.json").read_text())
    assert snap["after"] == snap["baseline"]


def test_split(tmp_path):
    """Сравнивает состав заданий при разбиении сессии.

    @param tmp_path Временный каталог теста.
    """
    for workers in [1, 3]:
        path = tmp_path / str(workers)
        assert execute(path, n=12, k=3, stage="wheel", batch=5, threads=workers)["total"]["complete"] == 1
        with closing(archive.connect(path)) as db:
            assert audit.audit(db)["states"] == 0
            finished = db.execute("SELECT COUNT(*) FROM branches WHERE done").fetchone()[0]
            assert finished == (0 if workers == 1 else 5)
            data = set(
                r[0]
                for r in db.execute(
                    "SELECT g.checksum FROM graphs g JOIN tasks t ON g.task=t.id WHERE g.d=t.ub"
                )
            )
        if workers == 1:
            serial = data
        else:
            assert serial == data


def test_budgets(tmp_path):
    """Проверяет соблюдение условий остановки по ресурсам.

    @param tmp_path Временный каталог теста.
    """
    for key, value in [("ram_gb", 0.01), ("storage_gb", 0.0001), ("min_free_gb", 1000000)]:
        s = execute(tmp_path / key, **{key: value}, stage="wheel", n=14, k=6, seconds=0.5)
        assert s["status"] == "stopped"
        assert "Контрольная точка" in s["message"]
    s = execute(tmp_path / "clock", n=18, k=6, seconds=0.1, slice_ms=20)
    assert 0.096 <= s["elapsed"] < 1.5
    with pytest.raises(ValueError):
        planner.validate_config(dict(n="7", k="3"))
    assert planner.validate_config(dict(until="12:30"))["seconds"] <= 86400


def test_archive_recovery(tmp_path):
    """Проверяет восстановление данных из резервной копии.

    @param tmp_path Временный каталог теста.
    """
    path = tmp_path / "A"
    execute(path)
    copy = tmp_path / "B"
    audit.backup(path, copy)
    with closing(archive.connect(copy)) as db:
        evidence = audit.audit(db)
        assert evidence["graphs"] >= 421
        q = archive.list_tasks(db, dict(kind="Q"))["rows"][0]
        record = archive.graph(db, q["id"])
    with archive.writer(path) as db, db:
        db.execute("UPDATE graphs SET e=X'31' WHERE id=?", (record["record_id"],))
    with closing(archive.connect(path)) as db, pytest.raises(ValueError):
        audit.audit(db)
    with closing(archive.connect(copy)) as db:
        assert audit.audit(db) == evidence
    for fmt in ("graph6", "sparse6", "json"):
        root = tmp_path / fmt
        obj = export.read(export.encode(record, fmt), fmt)
        tid = audit.ingest(root, obj)
        audit.ingest(root, obj)
        assert Controller(root).snapshot()["total"]["graphs"] == 2
        with closing(archive.connect(root)) as db:
            assert archive.graph(db, tid)["external"] == record["external"]
            assert audit.audit(db)["graphs"] == 2


def test_sat_pipeline(tmp_path):
    """Проверяет применение порогового решателя внутри вычислительной сессии.

    @param tmp_path Временный каталог теста.
    """
    res = execute(tmp_path, n=10, k=3, stage="wheel", strategy="proof", slice_ms=500)
    assert res["total"]["proved"] == 1
    with closing(archive.connect(tmp_path)) as db:
        t = archive.list_tasks(db)["rows"][0]
        assert t["lb"] == t["ub"] == 3
        assert audit.audit(db)["graphs"] > 0


def test_new_parent_invalidates_conditional(tmp_path):
    """Проверяет пересмотр условной оценки после появления нового основания.

    @param tmp_path Временный каталог теста.
    """
    # Сначала заведомо более длинное колесо, затем оптимальный конкурент.
    n, k = 8, 3
    h1 = [(0, 2), (1, 3), (4, 6), (5, 7)]
    h2 = [(0, 4), (1, 5), (2, 6), (3, 7)]
    with archive.writer(tmp_path) as db, db:
        sid = db.execute("INSERT INTO sessions(started,status) VALUES('now','running')").lastrowid
        p = archive.ensure(db, sid, n, k)
        q = archive.ensure(db, sid, n, k, 2, 1, 0, p["id"])
        archive.publish(db, sid, p, [solver.verified(n, k, 1, 0, h1, ())], "first", 0, {})
        a = solver.prepare(db, sid, archive.task(db, q["id"]), planner.DEFAULTS, 10)
        solver.commit(db, sid, a, solver.work(a))
        q0 = archive.task(db, q["id"])
        assert q0["ub"] and q0["provisional"] and not q0["proved"]
        archive.publish(db, sid, p, [solver.verified(n, k, 1, 0, h2, ())], "second", 0, {})
        q1 = archive.task(db, q["id"])
        assert q1["ub"] is None and not q1["proved"] and q1["classes"] == "0"
        assert audit.audit(db)["graphs"] == 3
