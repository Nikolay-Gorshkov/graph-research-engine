"""Фиксация зависимых строк в одной ревизии. Хеши не заменяют проверки доказательств."""

import hashlib
import json
from contextlib import contextmanager
from contextvars import ContextVar
from functools import wraps

from . import __version__

## Таблицы для участков поиска, регистрации задач и ревизий.
SCHEMA = """
CREATE TABLE IF NOT EXISTS grid_progress(
 session INTEGER PRIMARY KEY REFERENCES sessions, spec TEXT NOT NULL, cursor INTEGER NOT NULL,
 registered INTEGER NOT NULL, root TEXT NOT NULL);
CREATE TABLE IF NOT EXISTS partitions(
 task INTEGER REFERENCES tasks,length INTEGER,initial INTEGER,cap INTEGER,packets INTEGER,nodes INTEGER,
 finished INTEGER,frontier TEXT,chain TEXT, PRIMARY KEY(task,length));
CREATE TABLE IF NOT EXISTS revisions(
 task INTEGER PRIMARY KEY REFERENCES tasks,revision INTEGER NOT NULL,last_graph INTEGER NOT NULL,
 root TEXT NOT NULL,seal TEXT NOT NULL);
CREATE INDEX IF NOT EXISTS publication_order ON graphs(task,id);
CREATE TABLE IF NOT EXISTS unsealed(task INTEGER PRIMARY KEY);
"""


def _triggers():
    """Формирует триггеры SQLite, помечающие затронутые задачи до завершения публикации."""
    statements = []
    # Маркер живёт в той же транзакции, что и запись, и переживает аварийный выход.
    # UPDATE/DELETE ранее опубликованных графов и колёс не входят в протокол добавления.
    for table in (
        "tasks",
        "graphs",
        "branches",
        "checkpoints",
        "artifacts",
        "partitions",
        "revisions",
        "wheels",
    ):
        for event in ("INSERT", "UPDATE", "DELETE"):
            if event == "INSERT" and table == "wheels":
                continue
            key = "id" if table == "tasks" else "task"
            before = event == "DELETE"
            ref = "OLD" if before else "NEW"
            col = f"{ref}.{key}" if table != "wheels" else "0"
            if event != "INSERT" and table in ("wheels", "graphs"):
                col = "0"
            marker = f"INSERT INTO unsealed VALUES({col}) ON CONFLICT DO NOTHING;"
            if event == "UPDATE" and col != "0":
                marker += f"INSERT INTO unsealed VALUES(OLD.{key}) ON CONFLICT DO NOTHING;"
            statements.append(f"""CREATE TRIGGER IF NOT EXISTS mark_{table}_{event}
             AFTER {event} ON {table} BEGIN {marker} END;
            """)
    return "".join(statements)


SCHEMA += _triggers()
## Соединение, в котором выполняется текущая публикация.
_current = ContextVar("publication", default=None)


def digest(value):
    """Вычисляет контрольную сумму упорядоченной JSON-записи.

    @param value Набор полей ревизии, представимый в JSON.
    """
    return hashlib.sha256(
        json.dumps(value, separators=(",", ":"), sort_keys=True, allow_nan=False).encode()
    ).hexdigest()


def guard(db):
    """Обнаруживает несогласованную запись при чтении вне текущей публикации.

    @param db Соединение SQLite с реестром.
    """
    if _current.get() is not db and db.execute("SELECT 1 FROM unsealed LIMIT 1").fetchone():
        raise ValueError("Несогласованная ревизия архива. Проверьте снимок перед продолжением")


def parts(db, tid):
    """Читает состояние частей точного перебора для заданной задачи.

    @param db Соединение SQLite с реестром.
    @param tid Идентификатор задачи.
    """
    return [
        tuple(x)
        for x in db.execute(
            "SELECT length,initial,cap,packets,nodes,finished,frontier,chain FROM partitions WHERE task=? ORDER BY length",
            (tid,),
        )
    ]


def _signature(db, tid, rev, last, root):
    """Связывает состояние задачи, каталог и контрольные точки в одной ревизии.

    @param db Соединение SQLite с реестром.
    @param tid Идентификатор задачи.
    @param rev Номер ревизии задачи.
    @param last Последний учтённый идентификатор графа.
    @param root Сумма по накопленной последовательности графов.
    """

    def rows(sql):
        """Возвращает строки ревизии в порядке, заданном запросом."""
        return [tuple(x) for x in db.execute(sql, (tid,))]

    task = rows("SELECT * FROM tasks WHERE id=?")
    if len(task) != 1:
        raise ValueError("Нет задачи для ревизии")
    return digest(
        [
            __version__,
            rev,
            last,
            root,
            task,
            rows("SELECT length,done,visits FROM branches WHERE task=? ORDER BY length"),
            rows("SELECT kind,hex(checksum),version,seed FROM checkpoints WHERE task=? ORDER BY kind"),
            rows("SELECT kind,hex(digest) FROM artifacts WHERE task=? ORDER BY id"),
            parts(db, tid),
        ]
    )


def _extend(db, tid, last=0, root=""):
    """Дополняет цепочку контрольных сумм новыми представителями каталога.

    @param db Соединение SQLite с реестром.
    @param tid Идентификатор задачи.
    @param last Последний учтённый идентификатор графа.
    @param root Сумма для предыдущего участка последовательности.
    """
    for ident, wid, d, checksum in db.execute(
        "SELECT id,wheel,d,checksum FROM graphs WHERE task=? AND id>? ORDER BY id", (tid, last)
    ):
        root = digest([root, ident, wid, d, checksum.hex()])
        last = ident
    return last, root


def _seal(db, tid):
    """Регистрирует следующую согласованную ревизию изменённой задачи.

    @param db Соединение SQLite с реестром.
    @param tid Идентификатор задачи.
    """
    if not tid:
        raise ValueError("Замена неизменяемого графа вне процедуры переноса")
    row = db.execute("SELECT revision,last_graph,root FROM revisions WHERE task=?", (tid,)).fetchone()
    rev, last, root = tuple(row) if row else (0, 0, "")
    last, root = _extend(db, tid, last, root)
    seal = _signature(db, tid, rev + 1, last, root)
    db.execute("INSERT OR REPLACE INTO revisions VALUES(?,?,?,?,?)", (tid, rev + 1, last, root, seal))


def verify(db, tid):
    """Повторно вычисляет контрольную сумму ревизии по сохранённым записям.

    @param db Соединение SQLite с реестром.
    @param tid Идентификатор задачи.
    """
    row = db.execute("SELECT * FROM revisions WHERE task=?", (tid,)).fetchone()
    if not row:
        raise ValueError("Отсутствует ревизия задачи")
    last, root = _extend(db, tid)
    if (last, root) != (row["last_graph"], row["root"]) or row["seal"] != _signature(
        db, tid, row["revision"], last, root
    ):
        raise ValueError("Контрольная точка, публикация и каталог принадлежат разным ревизиям")


@contextmanager
def transaction(db):
    """Объединяет вложенные изменения в одну публикацию. Внешний COMMIT выполняет координатор.

    @param db Соединение SQLite с реестром.
    """
    if _current.get() is db:
        yield
        return
    if not db.in_transaction:
        db.execute("BEGIN IMMEDIATE")
    guard(db)
    token = _current.set(db)
    db.execute("SAVEPOINT gre_publication")
    try:
        yield
        for row in db.execute("SELECT task FROM unsealed").fetchall():
            _seal(db, row[0])
        db.execute("DELETE FROM unsealed")
    except BaseException:
        db.execute("ROLLBACK TO gre_publication")
        raise
    finally:
        _current.reset(token)
        db.execute("RELEASE gre_publication")


def atomic(fn):
    """Оборачивает операцию записи в контекст публикации журнала.

    @param fn Функция записи с соединением в первом аргументе.
    """

    @wraps(fn)
    def run(db, *args, **kwargs):
        """Вызывает операцию внутри транзакции координатора."""
        with transaction(db):
            return fn(db, *args, **kwargs)

    return run


def lengths(t):
    """Перечисляет возможные длины самой длинной хорды.

    @param t Строка задачи из реестра.
    """
    return list(range((t["k"] + 1) // 2, t["n"] // 2 + 1))


def progress(db, t, job, out):
    """Сопоставляет продолжение точного поиска с состоянием той же ветви до запуска.

    @param db Соединение SQLite с реестром.
    @param t Строка задачи из реестра.
    @param job Выданное задание с состоянием поиска.
    @param out Ответ вычислителя для данного задания.
    """
    tid = t["id"]
    ell = job.get("anchor_length", 0)
    old = db.execute("SELECT * FROM partitions WHERE task=? AND length=?", (tid, ell)).fetchone()
    cap = job["t"]["ub"]
    state = job["state"]
    frontier = hashlib.sha256(state).hexdigest() if state else ""
    if (old and (old["finished"] or old["frontier"] != frontier or cap > old["cap"])) or (
        not old and state
    ):
        raise ValueError("Повторный, чужой или пропущенный пакет перебора")
    if bool(out["done"]) == bool(out["state"]):
        raise ValueError("Противоречие между состоянием и завершением пакета")
    new = hashlib.sha256(out["state"]).hexdigest() if out["state"] else ""
    packages = 1 + (old["packets"] if old else 0)
    nodes = out["stats"]["nodes"] + (old["nodes"] if old else 0)
    chain = digest(
        [
            old["chain"] if old else "",
            tid,
            ell,
            cap,
            frontier,
            new,
            packages,
            nodes,
            [(h, e, d) for h, e, d, _ in out["results"]],
        ]
    )
    db.execute(
        "INSERT OR REPLACE INTO partitions VALUES(?,?,?,?,?,?,?,?,?)",
        (tid, ell, old["initial"] if old else cap, cap, packages, nodes, int(out["done"]), new, chain),
    )


def check_progress(db, t):
    """Проверяет согласованность участков перебора с сохранёнными точками продолжения.

    @param db Соединение SQLite с реестром.
    @param t Строка задачи из реестра.
    """
    tid = t["id"]
    branches = {
        r[0]: (r[1], r[2])
        for r in db.execute("SELECT length,done,visits FROM branches WHERE task=? ORDER BY length", (tid,))
    }
    if branches and (t["kind"] != "P" or list(branches) != lengths(t)):
        raise ValueError("Не все обязательные длины якоря представлены")
    rows = parts(db, tid)
    seen = set()
    points = dict(
        db.execute(
            "SELECT kind,lower(hex(checksum)) FROM checkpoints WHERE task=? AND kind LIKE 'exact%'", (tid,)
        )
    )
    for ell, initial, cap, packets, nodes, done, frontier, chain in rows:
        key = f"exact:{ell}" if ell else "exact"
        if (
            not t["ub"]
            or not initial >= cap >= t["ub"]
            or packets < 1
            or nodes < 0
            or done not in (0, 1)
            or len(chain) != 64
            or bool(done) == bool(frontier)
            or points.pop(key, "") != frontier
        ):
            raise ValueError("Несогласованный порог или фронт точного поиска")
        if (branches and branches.get(ell) != (done, packets)) or (not branches and ell):
            raise ValueError("Утрачена ветвь точного поиска или изменён её статус")
        seen.add(ell)
    if points or any(branches[i] != (0, 0) for i in branches.keys() - seen):
        raise ValueError("Отсутствует журнал пакетов ветви")
    if t["complete"] and rows and (seen != (set(branches) or {0}) or not all(r[5] for r in rows)):
        raise ValueError("Получена неполная совокупность ветвей")
    return rows
