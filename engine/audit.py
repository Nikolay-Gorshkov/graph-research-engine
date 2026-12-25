"""Перечитывание объектов архива и артефактов. Не требует доверия к сохранённым метрикам."""

import json
import sqlite3
import sys
from contextlib import closing
from pathlib import Path

from . import archive as store
from . import coverage, evidence, journal, report, solver, verify
from .archive import js
from .codec import implicit_count, virtual_at, virtual_rank

# Лимит дополнительных данных одного аудита. Метрики храним как одну строку JSON.
## Бюджет памяти для повторно используемых метрик в байтах.
_METRIC_BYTES = 2 * 1024 * 1024
## Оценка накладных расходов на одну запись словаря.
_METRIC_SLOT = max(128, sys.getsizeof({0: None}) - sys.getsizeof({}))


def _require(ok, message):
    """Останавливает проверку при нарушении инварианта реестра.

    @param ok Проверяемое условие.
    @param message Сообщение при нарушении условия.
    """
    if not ok:
        raise ValueError(message)


def audit(db, tid=None, *, replay=False):
    """Сверяет записи, зависимости и доказательства в одном снимке без исправления данных.

    @param db Соединение SQLite с реестром.
    @param tid Идентификатор задачи.
    @param replay Повторить ограниченные точные переборы с исходной позиции.
    """
    try:
        return _audit(db, tid, replay)
    except (TypeError, KeyError, IndexError, OverflowError, RecursionError) as exc:
        raise ValueError("Повреждённая структура записи архива") from exc


def _audit(db, tid, replay):
    """Обходит зависимости задач и переиспользует показатели колёс в пределах одного запуска.

    @param db Соединение SQLite с реестром.
    @param tid Идентификатор задачи.
    @param replay Повторить ограниченные точные переборы с исходной позиции.
    """
    _require(
        [r[0] for r in db.execute("PRAGMA integrity_check")] == ["ok"]
        and not db.execute("PRAGMA foreign_key_check").fetchone(),
        "Нарушена целостность SQLite",
    )
    counts = dict(tasks=0, graphs=0, states=0, artifacts=0, implicit=0, trusted_dfs=0)
    checked, active, wheels = {}, set(), {}
    seen_keys = {}
    metrics = {}
    remaining = _METRIC_BYTES - sys.getsizeof(metrics)

    def wheel(wid):
        """Декодирует основание и ограничивает объём сохранённых метрик."""
        nonlocal remaining
        if wid not in wheels:
            par = store.one(db, "SELECT n,k FROM wheels WHERE id=?", wid)
            h, cap = store.wheel(db, wid)
            n, k = par["n"], par["k"]
            checked_h = verify.check(n, k, 1, 0, h, expected=cap)
            _require(solver.canonical(n, 1, h, ())[0] == h, "Не каноническое колесо")
            key = n, k, h
            _require(seen_keys.setdefault(key, wid) == wid, "Повтор родительского класса")
            wheels[wid] = (n, k, h, cap)
            if remaining > 0:
                encoded = js(checked_h)
                # Ключ уже живёт в wheels. Резерв на слот словаря с запасом на рост CPython.
                remaining -= sys.getsizeof(encoded) + _METRIC_SLOT
                if remaining >= 0:
                    metrics[wid] = encoded
        return wheels[wid]

    def visit(ident):
        """Проверяет задачу и её зависимости с обнаружением циклических ссылок."""
        if ident in checked:
            return checked[ident]
        _require(ident not in active, "Цикл зависимостей доказательства")
        active.add(ident)
        t = store.task(db, ident)
        counts["tasks"] += 1
        store.domain(db, t)
        n, k, w, l = (t[x] for x in "nkwl")
        _require(
            all(
                type(t[x]) is int and t[x] in (0, 1)
                for x in ("proved", "complete", "provisional", "implicit")
            ),
            "Не двоичные флаги статусов",
        )
        _require(
            type(t["classes"]) is str
            and t["classes"] == str(int(t["classes"]))
            and t["graphs"] >= 0
            and int(t["classes"]) >= 0,
            "Некорректные мощности",
        )
        if t["ref"]:
            _require(wheel(t["ref"])[:2] == (n, k), "Колесо вне области R")
        counts["artifacts"] += evidence.validate(db, t, visit)
        cert = json.loads(t["cert"])
        _require(
            bool(t["proved"]) == (t["ub"] is not None and t["lb"] == t["ub"] and not t["provisional"])
            and (not t["complete"] or t["proved"]),
            "Противоречивый статус доказательства",
        )
        parts = journal.check_progress(db, t)
        points = list(db.execute("SELECT kind FROM checkpoints WHERE task=?", (ident,)))
        _require(not (t["complete"] and points), "Закрыта задача с открытым состоянием")
        for point in points:
            store.checkpoint(db, ident, point["kind"])
            counts["states"] += 1
        if t["kind"] == "Q":
            p = visit(t["parent"])
            _require(t["provisional"] == 1 - p["proved"], "Изменился статус родителя")
            _require(
                not (
                    parts or points or db.execute("SELECT 1 FROM graphs WHERE task=?", (ident,)).fetchone()
                ),
                "У Q есть собственные объекты перебора",
            )
            parent_ids = store.parents(db, p)
            related = {}
            for r in db.execute("SELECT id FROM tasks WHERE parent=?", (ident,)):
                child = visit(r[0])
                _require(
                    child["kind"] == "R" and all(child[x] == t[x] for x in "nkwl"),
                    "Несовпадение области Q и R",
                )
                ref = child["ref"]
                if wheel(ref)[3] == p["ub"]:
                    _require(
                        ref in parent_ids and ref not in related, "Посторонний или повторный родитель Q"
                    )
                    related[ref] = child
            best = min((r["ub"] for r in related.values() if r["ub"] is not None), default=None)
            winners = [r for r in related.values() if best is not None and r["ub"] == best]
            count = sum(int(r["classes"]) for r in winners)
            _require(
                t["graphs"] == sum(r["graphs"] for r in winners)
                and bool(t["implicit"]) == any(r["implicit"] for r in winners),
                "Состав сводки Q изменён",
            )
            if t["complete"]:
                _require(
                    p["complete"]
                    and parent_ids == set(related)
                    and bool(winners)
                    and all(r["complete"] or r["lb"] > best for r in related.values()),
                    "Полнота Q не следует из R",
                )
        else:
            _require(not t["provisional"], "Предварительным может быть только результат Q")
            best, count = None, 0
            keys = set()
            for obj in db.execute("SELECT * FROM graphs WHERE task=?", (ident,)):
                _require(wheel(obj["wheel"])[:2] == (n, k), "Колесо другого порядка или степени")
                record = store.decode(db, obj)
                h, e = record["chords"], record["external"]
                wid = obj["wheel"]
                if w == 1 and wid in metrics:
                    _require(
                        record["wheel_id"] == wid and not e and (n, k, h, record["diameter"]) == wheel(wid),
                        "Граф P не совпал с проверенным колесом",
                    )
                    actual = json.loads(metrics[wid])
                else:
                    actual = json.loads(js(verify.verify_record(record)))
                    _require(solver.canonical(n, w, h, e) == (h, e), "Архив содержит неканоническую запись")
                _require(actual == record["stats"], "Проверяемые показатели не совпали")
                _require((h, e) not in keys, "Повтор математического класса")
                keys.add((h, e))
                if best is None or actual["diameter"] < best:
                    best, count = actual["diameter"], 0
                count += int(best == actual["diameter"])
                counts["graphs"] += 1
            _require(count == t["graphs"], "Неверное количество лучших графов")
            proof = [c for c in cert if c["id"] in evidence.COVERAGE]
            _require(len(proof) == t["complete"], "Нет однозначного основания полноты")
            if proof:
                coverage.validate(db, t, proof[0], visit, replay=replay)
                counts["trusted_dfs"] += int(proof[0]["id"] == "exhaustion")
            if t["implicit"]:
                _require(t["complete"] and t["ref"], "Необоснованный неявный каталог")
                count = implicit_count(n)
                for index in {0, count // 2, count - 1}:
                    _require(
                        virtual_rank(n, l, virtual_at(n, l, index)) == index,
                        "Нарушено восстановление по номеру",
                    )
                counts["implicit"] += 1
        _require(best == t["ub"] and count == int(t["classes"]), f"Повреждён индекс задачи №{ident}")
        journal.verify(db, ident)
        checked[ident] = t
        active.remove(ident)
        return t

    try:
        if tid is None:
            from . import planner

            for row in db.execute(
                "SELECT s.id,s.config,s.cursor FROM grid_progress g JOIN sessions s ON s.id=g.session"
            ):
                cfg = planner.DEFAULTS | json.loads(row["config"])
                planner.check_grid(db, row["id"], cfg, row["cursor"])
            for par in db.execute("SELECT id FROM wheels"):
                wheel(par[0])
            for r in db.execute("SELECT id FROM tasks"):
                visit(r[0])
        else:
            visit(tid)
        journal.guard(db)
        return counts
    finally:
        # Рекурсивное замыкание visit может жить до следующей сборки циклов.
        metrics.clear()


def backup(root, dest):
    """Копирует согласованный снимок SQLite и проверяет полученный реестр.

    @param root Каталог реестра и отчётов.
    @param dest Каталог назначения.
    """
    dest = Path(dest).resolve()
    dest.mkdir(parents=True, exist_ok=True)
    file = dest / "registry.sqlite"
    if file.exists():
        raise ValueError("Для копии нужен каталог без реестра")
    with closing(store.connect(root)) as source, closing(sqlite3.connect(file)) as target:
        source.backup(target)
        if target.execute("PRAGMA integrity_check").fetchone()[0] != "ok":
            raise ValueError("Ошибка проверки снимка")
    for f in (Path(root) / "reports").glob("*"):
        if f.suffix in (".md", ".json"):
            (dest / "reports").mkdir(exist_ok=True)
            report.atomic(dest / "reports" / f.name, f.read_bytes())
    return file


def ingest(root, record):
    """Независимо проверяет представителя перед импортом в реестр.

    @param root Каталог реестра и отчётов.
    @param record Проверенный при чтении граф с параметрами и рёбрами.
    """
    # Статусы импортированного файла не принимаются даже при совпадении версии.
    n, k, w, l = (record[x] for x in "nkwl")
    verify.verify_record(record)
    item = solver.verified(n, k, w, l, record["chords"], record["external"])
    wh = solver.verified(n, k, 1, 0, item[0], ())
    with store.writer(root) as db, db:
        sid = db.execute(
            """INSERT INTO sessions(started,status,config,host,baseline,version)
             VALUES(?,?,?,?,?,?)""",
            (
                report.now(),
                "running",
                js(dict(n=n, k=k, w=w, l=l, stage="wheel" if w == 1 else "cylinder")),
                js(report.host()),
                js(store.totals(db)),
                store.__version__,
            ),
        ).lastrowid
        p = store.ensure(db, sid, n, k)
        if not p["complete"]:
            store.publish(db, sid, p, [wh], "Проверенный импорт", 0, {})
        if w > 1:
            ref = store.remember(db, n, k, item[0], wh[2])
            q = store.ensure(db, sid, n, k, w, l, 0, p["id"]) if p["ub"] == wh[2] else None
            r = store.ensure(db, sid, n, k, w, l, ref, q["id"] if q else None)
            if not r["complete"]:
                store.publish(db, sid, r, [item], "Проверенный импорт", 0, {})
            if q:
                store.refresh(db, sid, q)
        db.execute(
            "UPDATE sessions SET status='completed',ended=?,message='Импорт с перепроверкой' WHERE id=?",
            (report.now(), sid),
        )
        report.summary(db, Path(root), sid)
        return p["id"] if w == 1 else r["id"]
