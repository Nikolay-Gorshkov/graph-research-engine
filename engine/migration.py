"""Безопасный перенос объектов v1. Старые статусы и стек DFS никогда не импортируются."""

import hashlib
import json
import os
import sqlite3
import tempfile
from contextlib import closing
from pathlib import Path

from . import archive as store
from . import audit, codec, evidence, journal, solver, verify


def _wheel(old, wid, n, k):
    """Восстанавливает колесо из прежней схемы с проверкой параметров.

    @param old Соединение с исходной базой версии 1.
    @param wid Идентификатор колеса.
    @param n Число вершин в колесе.
    @param k Степень вершины внутри колеса.
    """
    row = store.one(old, "SELECT * FROM wheels WHERE id=?", wid)
    if (
        not row
        or (row["n"], row["k"]) != (n, k)
        or codec.digest(n, k, 1, 0, row["h"], b"") != row["checksum"]
    ):
        raise ValueError("Повреждено колесо или его область")
    h = codec.unpack(n, k, 1, 0, row["h"])
    item = solver.verified(n, k, 1, 0, h, (), row["d"])
    if item[0] != h:
        raise ValueError("Нарушена каноническая нумерация v1")
    return row, h


def _copy_graphs(old, db, t, new):
    """Проверяет сохранённые графы перед переносом в новый каталог.

    @param old Соединение с исходной базой версии 1.
    @param db Соединение SQLite с реестром.
    @param t Строка задачи из реестра.
    @param new Запись соответствующей задачи в новом реестре.
    """
    n, k, w, l = (t[x] for x in "nkwl")
    count = 0
    # Худшие объекты тоже сохраняются в истории.
    rows = old.execute("SELECT * FROM graphs WHERE task=? ORDER BY d DESC,id", (t["id"],))
    for obj in rows:
        wr, h = _wheel(old, obj["wheel"], n, k)
        if w > 1 and obj["wheel"] != t["ref"] or w == 1 and obj["e"]:
            raise ValueError("Подмена родителя графа v1")
        if codec.digest(n, k, w, l, wr["h"], obj["e"]) != obj["checksum"]:
            raise ValueError("Повреждённые данные v1")
        e = codec.unpack(n, k, w, l, obj["e"]) if w > 1 else ()
        item = solver.verified(n, k, w, l, h, e, obj["d"])
        if item[:2] != (h, e):
            raise ValueError("Не каноническая запись v1")
        store.publish(db, None, new, [item], "Перенос проверенного объекта", 0, {})
        count += 1
    return count


def _proofs(old, db, t, new, report):
    """Восстанавливает основания границ, которые можно перепроверить при переносе.

    @param old Соединение с исходной базой версии 1.
    @param db Соединение SQLite с реестром.
    @param t Строка задачи из реестра.
    @param new Запись соответствующей задачи в новом реестре.
    @param report Сводка перенесённых и отклонённых данных.
    """
    # Применяются только заново подтверждённые факты о той же самой задаче.
    for obj in old.execute("SELECT * FROM artifacts WHERE task=?", (t["id"],)):
        try:
            if obj["kind"] != "sat" or hashlib.sha256(obj["data"]).digest() != obj["digest"]:
                raise ValueError("Повреждённый файл доказательства")
            check = evidence.verify_artifact(db, new, obj["data"])
            target = check["params"]["target"]
            if check["status"] == "UNSAT" and new["ub"] is not None and target >= new["ub"]:
                raise ValueError("Артефакт противоречит найденному графу")
        except (ValueError, TypeError, KeyError) as exc:
            report["excluded_artifacts"].append([t["id"], obj["id"], str(exc)])
            continue
        with journal.transaction(db):
            db.execute(
                "INSERT INTO artifacts(task,kind,digest,data) VALUES(?,?,?,?)",
                (new["id"], "sat", obj["digest"], obj["data"]),
            )
            report["checked_artifacts"] += 1
            if check["status"] == "UNSAT" and target + 1 > new["lb"]:
                cert = json.loads(new["cert"]) + [
                    dict(id="sat_rup", v=1, lb=target + 1, digest=obj["digest"].hex())
                ]
                store._update(db, None, new, "Проверка SAT", lb=target + 1, cert=store.js(cert))


def _convert(old, db, report):
    """Переносит задачи и проверенные графы в пустой реестр.

    @param old Соединение с исходной базой версии 1.
    @param db Соединение SQLite с реестром.
    @param report Сводка перенесённых и отклонённых данных.
    """
    mapping = {}
    original = {}
    for row in old.execute(
        "SELECT * FROM tasks ORDER BY CASE kind WHEN 'P' THEN 0 WHEN 'Q' THEN 1 ELSE 2 END,id"
    ):
        t = dict(row)
        tid, kind = t["id"], t["kind"]
        n, k, w, l = (t[x] for x in "nkwl")
        verify.validate(n, k, w, l)
        ref = 0
        if (
            kind != ("P" if w == 1 else "R" if t["ref"] else "Q")
            or t["stage"] != (1 if w == 1 else 2)
            or (w == 1 and t["ref"])
        ):
            raise ValueError("Неверный вид задачи v1")
        parent = mapping[t["parent"]] if t["parent"] is not None else None
        if kind == "R":
            wr, h = _wheel(old, t["ref"], n, k)
            ref = store.remember(db, n, k, h, wr["d"])
        new = store.ensure(db, None, n, k, w, l, ref, parent)
        if new["id"] in original:
            raise ValueError("Разные задачи v1 описывают один родительский класс")
        mapping[tid] = new["id"]
        original[new["id"]] = t
        if kind != "Q":
            report["checked_graphs"] += _copy_graphs(old, db, t, new)
        elif old.execute("SELECT 1 FROM graphs WHERE task=?", (tid,)).fetchone():
            raise ValueError("Неожиданный собственный граф Q")
        _proofs(old, db, t, new, report)
        if kind != "Q" and new["ub"]:
            if (w == 1 and k == n - 1) or (w > 1 and l == n * (w - 1)):
                store.publish(db, None, new, [], "Конструкция", 0, {}, done=True)
            elif w == 2 and (l == n - 1 or (l == 1 and (k == n - 1 or (wr["d"] == 2 and n > 2 * k + 1)))):
                store.publish(db, None, new, [], "Неявный каталог", 0, {}, done=True, implicit=True)
        if kind == "R" and parent:
            store.refresh(db, None, dict(id=parent))
    for ident, t in original.items():
        new = store.task(db, ident)
        if t["kind"] == "Q":
            store.refresh(db, None, new)
        report["tasks"].append(
            dict(
                old=t["id"],
                new=ident,
                kind=t["kind"],
                previous_claim=[t["lb"], t["ub"], t["proved"], t["complete"]],
                rederived=[new["lb"], new["ub"], new["proved"], new["complete"]],
                restart=not bool(new["complete"]),
            )
        )
    report["discarded_checkpoints"] = old.execute("SELECT count(*) FROM checkpoints").fetchone()[0]
    report["distinct_records"] = db.execute("SELECT count(*) FROM graphs").fetchone()[0]
    report["verification"] = audit.audit(db)


def migrate(root, dest=None):
    """Проверяет перенос базы v1 во временном каталоге. При наличии пути назначения сохраняет результат после проверки.

    @param root Каталог реестра и отчётов.
    @param dest Каталог назначения.
    """
    root = Path(root).resolve(strict=True)
    file = root / "registry.sqlite"
    if not file.is_file() or file.is_symlink():
        raise ValueError("Требуется исходный файл реестра v1")
    if dest is not None:
        if Path(dest).is_symlink():
            raise ValueError("Ссылка не может быть назначением переноса")
        dest = Path(dest).resolve()
        if dest.is_relative_to(root) or dest.exists():
            raise ValueError("Выберите отдельный новый каталог для переноса")
        dest.parent.mkdir(parents=True, exist_ok=True)
    with tempfile.TemporaryDirectory(dir=dest.parent if dest else None, prefix="gre-stage-") as tmp:
        snapshot = Path(tmp) / "source.sqlite"
        target = Path(tmp) / "validated"
        with (
            closing(sqlite3.connect(file.as_uri() + "?mode=ro", uri=True)) as src,
            closing(sqlite3.connect(snapshot)) as old,
        ):
            src.execute("BEGIN")
            if src.execute("PRAGMA user_version").fetchone()[0] != 1:
                raise ValueError("Ожидался источник v1")
            src.backup(old)
        report = dict(
            dry_run=dest is None, checked_graphs=0, tasks=[], checked_artifacts=0, excluded_artifacts=[]
        )
        with snapshot.open("rb") as stream:
            report["source_copy_sha256"] = hashlib.file_digest(stream, "sha256").hexdigest()
        with closing(sqlite3.connect(snapshot.as_uri() + "?mode=ro", uri=True)) as old:
            old.row_factory = sqlite3.Row
            if (
                old.execute("PRAGMA integrity_check").fetchone()[0] != "ok"
                or old.execute("PRAGMA foreign_key_check").fetchone()
            ):
                raise ValueError("Исходный снимок SQLite v1 несогласован")
            with store.writer(target) as db, db:
                _convert(old, db, report)
        if dest is not None:
            (target / "migration.json").write_text(json.dumps(report, indent=2, ensure_ascii=False) + "\n")
            if dest.exists():
                raise ValueError("Назначение занято")
            os.rename(target, dest)
        return report
