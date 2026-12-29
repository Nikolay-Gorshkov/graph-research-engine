"""SQLite WAL. Один координатор, неизменяемые объекты, ссылки P → H → R → Q."""

import fcntl
import hashlib
import json
import sqlite3
import time
from contextlib import closing, contextmanager
from functools import lru_cache
from pathlib import Path

from . import __version__, journal
from .codec import digest, fingerprint, implicit_count, pack, unpack, virtual_at
from .rules import bound
from .verify import check

## Определения таблиц, индексов и триггеров реестра SQLite.
SCHEMA = (
    """
CREATE TABLE IF NOT EXISTS sessions(
 id INTEGER PRIMARY KEY, started TEXT NOT NULL, ended TEXT, status TEXT NOT NULL, config TEXT,
 host TEXT, elapsed REAL DEFAULT 0, cursor INTEGER DEFAULT 0, baseline TEXT, message TEXT DEFAULT '',
 report TEXT, resources TEXT DEFAULT '{}', version TEXT);
CREATE TABLE IF NOT EXISTS wheels(
 id INTEGER PRIMARY KEY, n INTEGER, k INTEGER, h BLOB, d INTEGER, checksum BLOB,key BLOB NOT NULL,
 UNIQUE(n,k,h));
CREATE TABLE IF NOT EXISTS tasks(
 id INTEGER PRIMARY KEY, kind TEXT CHECK(kind IN ('P','Q','R')), stage INTEGER,
 n INTEGER,k INTEGER,w INTEGER,l INTEGER, ref INTEGER DEFAULT 0,
 parent INTEGER REFERENCES tasks, lb INTEGER NOT NULL, ub INTEGER,
 proved INTEGER DEFAULT 0, complete INTEGER DEFAULT 0, provisional INTEGER DEFAULT 0,
 classes TEXT DEFAULT '0', graphs INTEGER DEFAULT 0, implicit INTEGER DEFAULT 0,
 reason TEXT, cert TEXT, method TEXT DEFAULT '', elapsed REAL DEFAULT 0,
 attempts INTEGER DEFAULT 0, nodes INTEGER DEFAULT 0, steps INTEGER DEFAULT 0,
 changed REAL DEFAULT 0, touched REAL DEFAULT 0, version TEXT, created INTEGER REFERENCES sessions,
 UNIQUE(n,k,w,l,ref), CHECK(ub IS NULL OR lb<=ub), CHECK(complete<=proved),
 CHECK(proved=0 OR (provisional=0 AND ub IS NOT NULL AND lb=ub)));
CREATE INDEX IF NOT EXISTS parent_tasks ON tasks(parent,ub);
CREATE TABLE IF NOT EXISTS graphs(
 id INTEGER PRIMARY KEY, task INTEGER REFERENCES tasks, wheel INTEGER REFERENCES wheels,
 e BLOB, d INTEGER NOT NULL, checksum BLOB, key BLOB NOT NULL,stats TEXT, created INTEGER REFERENCES sessions,
 UNIQUE(task,wheel,e));
CREATE INDEX IF NOT EXISTS graphbest ON graphs(task,d,id);
CREATE INDEX IF NOT EXISTS graphsession ON graphs(created);
CREATE TABLE IF NOT EXISTS checkpoints(
 task INTEGER REFERENCES tasks, kind TEXT, state BLOB, checksum BLOB, version TEXT, seed TEXT, PRIMARY KEY(task,kind));
CREATE TABLE IF NOT EXISTS branches(
 task INTEGER REFERENCES tasks, length INTEGER, done INTEGER DEFAULT 0, visits INTEGER DEFAULT 0,
 PRIMARY KEY(task,length));
CREATE TABLE IF NOT EXISTS scope(
 session INTEGER REFERENCES sessions,task INTEGER REFERENCES tasks, PRIMARY KEY(session,task));
CREATE TABLE IF NOT EXISTS changes(
 session INTEGER REFERENCES sessions, task INTEGER REFERENCES tasks, lb INTEGER, ub INTEGER, proved INTEGER,
 classes TEXT, complete INTEGER, PRIMARY KEY(session,task));
CREATE TABLE IF NOT EXISTS history(
 id INTEGER PRIMARY KEY,session INTEGER REFERENCES sessions,task INTEGER REFERENCES tasks,
 stamp REAL, method TEXT, lb INTEGER, ub INTEGER, proved INTEGER, complete INTEGER,
 classes TEXT, elapsed REAL, stats TEXT, cert TEXT);
CREATE INDEX IF NOT EXISTS events_session ON history(session,task);
CREATE TABLE IF NOT EXISTS artifacts(
 id INTEGER PRIMARY KEY,task INTEGER REFERENCES tasks, kind TEXT, digest BLOB UNIQUE, data BLOB);
CREATE INDEX IF NOT EXISTS wheel_key ON wheels(n,k,key);
CREATE INDEX IF NOT EXISTS graph_key ON graphs(task,wheel,key);
PRAGMA user_version=2;
"""
    + journal.SCHEMA
)


def js(x):
    """Сериализует запись в компактный JSON с запретом NaN и бесконечностей.

    @param x Объект, допускающий сериализацию в JSON.
    """
    return json.dumps(x, ensure_ascii=False, separators=(",", ":"), allow_nan=False)


class _Reader(sqlite3.Connection):
    """Соединение только для чтения со штампом последнего проверенного снимка."""

    ## Версия снимка в текущем соединении после успешного аудита.
    verified_snapshot = None


def validate_read(db):
    """Проверяет новый снимок перед чтением. Штампы разных соединений несопоставимы.

    @param db Соединение SQLite с реестром.
    """
    if isinstance(db, _Reader):
        if not db.in_transaction:
            db.execute("BEGIN")
            db.verified_snapshot = None
        # Сначала берём снимок, затем его версию. Явный SQL COMMIT и новый BEGIN
        # могут пройти в обход методов Python. Версии сравнимы только внутри db.
        journal.guard(db)
        stamp = db.execute("PRAGMA main.data_version").fetchone()[0]
        if db.verified_snapshot != stamp:
            from .audit import audit

            audit(db)
            db.verified_snapshot = stamp
    else:
        journal.guard(db)


def connect(root, write=False):
    """Открывает реестр в режиме чтения или подготавливает схему для записи.

    @param root Каталог реестра и отчётов.
    @param write Режим записи с созданием схемы при первом запуске.
    @return Соединение SQLite, которое закрывает вызывающая сторона.
    """
    path = Path(root).resolve() / "registry.sqlite"
    if write:
        path.parent.mkdir(parents=True, exist_ok=True)
        db = sqlite3.connect(path, timeout=10)
        version = db.execute("PRAGMA user_version").fetchone()[0]
        if version not in (0, 2) or (
            not version and db.execute("SELECT 1 FROM sqlite_master LIMIT 1").fetchone()
        ):
            db.close()
            raise ValueError("Несовместимая версия базы. Выполните отдельный перенос migrate")
        db.execute("PRAGMA journal_mode=WAL")
        db.execute("PRAGMA synchronous=FULL")
        db.execute("PRAGMA foreign_keys=ON")
        if not version:
            db.executescript("BEGIN;" + SCHEMA + "COMMIT;")
    else:
        db = sqlite3.connect(path.as_uri() + "?mode=ro", uri=True, timeout=5, factory=_Reader)
        db.execute("BEGIN")
    version = db.execute("PRAGMA user_version").fetchone()[0]
    if version != 2:
        db.close()
        if not version:
            raise sqlite3.OperationalError("Первичная инициализация реестра ещё не завершена")
        raise ValueError("Старый формат реестра. Проверьте копию командой migrate")
    db.row_factory = sqlite3.Row
    return db


@contextmanager
def writer(root):
    """Удерживает блокировку на запись, пока открыт контекст координатора.

    @param root Каталог реестра и отчётов.
    """
    root = Path(root)
    root.mkdir(exist_ok=True, parents=True)
    with (root / "writer.lock").open("a") as lock:
        try:
            fcntl.flock(lock, fcntl.LOCK_EX | fcntl.LOCK_NB)
        except BlockingIOError:
            raise RuntimeError("Эта база уже открыта другим координатором")
        with closing(connect(root, True)) as db:
            if db.execute("SELECT 1 FROM tasks LIMIT 1").fetchone():
                from .audit import audit

                audit(db)
            yield db


def one(db, sql, *params):
    """Читает первую строку запроса.

    @param db Соединение SQLite с реестром.
    @param sql Текст запроса с параметрами.
    @param params Значения подстановок в запросе.
    @return Словарь полей или None, если результат пуст.
    """
    r = db.execute(sql, params).fetchone()
    return dict(r) if r else None


def task(db, id):
    """Извлекает строку задачи по идентификатору. Отсутствие записи считается ошибкой.

    @param db Соединение SQLite с реестром.
    @param id Идентификатор задачи в реестре.
    """
    t = one(db, "SELECT * FROM tasks WHERE id=?", id)
    if not t:
        raise ValueError("Задача не найдена")
    return t


@lru_cache(maxsize=256)
def _small_chords(n, k, h):
    """Запоминает результат декодирования небольшого колеса по полному содержимому записи.

    @param n Число вершин в колесе.
    @param k Степень вершины внутри колеса.
    @param h Полная двоичная запись хорд GRE1.
    """
    # Ключ включает все байты. Не кешируем статус, ID строки, диаметр и снимок.
    return unpack(n, k, 1, 0, h)


def wheel(db, id):
    """Сверяет контрольную сумму и поисковый ключ колеса.

    @param db Соединение SQLite с реестром.
    @param id Идентификатор колеса в таблице wheels.
    @return Хорды в нумерации выделенного цикла и сохранённый диаметр.
    """
    obj = one(db, "SELECT * FROM wheels WHERE id=?", id)
    if not obj:
        raise ValueError("Колесо не найдено")
    n, k, h = obj["n"], obj["k"], obj["h"]
    if digest(n, k, 1, 0, h, b"") != obj["checksum"]:
        raise ValueError("Повреждение записи колеса")
    chords = _small_chords(n, k, h) if n * (k - 2) <= 512 else unpack(n, k, 1, 0, h)
    if obj["key"] != fingerprint(n, k, 1, 0, chords, h):
        raise ValueError("Неверный ключ колеса")
    return chords, obj["d"]


def remember(db, n, k, h, d):
    """Проверяет диаметр и каноничность колеса перед записью.

    @param db Соединение SQLite с реестром.
    @param n Число вершин в колесе.
    @param k Степень вершины внутри колеса.
    @param h Хорды фиксированного колеса в локальной нумерации.
    @param d Диаметр графа.
    @return Идентификатор нового или уже сохранённого колеса.
    """
    from .solver import canonical

    check(n, k, 1, 0, h, expected=d)
    if canonical(n, 1, h, ())[0] != tuple(h):
        raise ValueError("Ожидалось каноническое колесо")
    return _remember_verified(db, n, k, h, d)


def _remember_verified(db, n, k, h, d):
    """Ищет дубликат по ключу и сверяет хорды перед добавлением нового основания.

    @param db Соединение SQLite с реестром.
    @param n Число вершин в колесе.
    @param k Степень вершины внутри колеса.
    @param h Хорды фиксированного колеса в локальной нумерации.
    @param d Диаметр графа.
    """
    blob = pack(n, k, 1, 0, h)
    key = fingerprint(n, k, 1, 0, h, blob)
    for row in db.execute("SELECT id FROM wheels WHERE n=? AND k=? AND key=?", (n, k, key)):
        stored, diameter = wheel(db, row[0])
        if stored == tuple(h):
            if d != diameter:
                raise ValueError("Разные диаметры для одного колеса")
            return row[0]
    return db.execute(
        "INSERT INTO wheels(n,k,h,d,checksum,key) VALUES(?,?,?,?,?,?)",
        (n, k, blob, d, digest(n, k, 1, 0, blob, b""), key),
    ).lastrowid


def domain(db, t):
    """Проверяет тип задачи, версию и согласованность параметров в цепочке P, Q, R.

    @param db Соединение SQLite с реестром.
    @param t Строка задачи из реестра.
    """
    from .verify import validate

    n, k, w, l = (t[x] for x in "nkwl")
    validate(n, k, w, l)
    ref = t["ref"]
    expected = "P" if w == 1 else "R" if ref else "Q"
    if (
        t["kind"] != expected
        or t["stage"] != (1 if w == 1 else 2)
        or type(ref) is not int
        or ref < 0
        or t["version"] != __version__
    ):
        raise ValueError("Неверный вид, этап или версия задачи")
    if w == 1:
        if ref or t["parent"] is not None:
            raise ValueError("У задачи P не должно быть родителя")
        return
    if ref and not one(db, "SELECT id FROM wheels WHERE id=? AND n=? AND k=?", ref, n, k):
        raise ValueError("Колесо вне области R")
    if not ref or t["parent"] is not None:
        p = task(db, t["parent"])
        expected_parent = ("Q", n, k, w, l, 0) if ref else ("P", n, k, 1, 0, 0)
        if tuple(p[x] for x in ("kind", "n", "k", "w", "l", "ref")) != expected_parent:
            raise ValueError("Параметры P, Q и R не согласованы")
        if ref:
            domain(db, p)


def parents(db, p):
    """Возвращает номера оснований, достигающих текущей верхней границы задачи P.

    @param db Соединение SQLite с реестром.
    @param p Запись родительской задачи P.
    """
    return {r[0] for r in db.execute("SELECT wheel FROM graphs WHERE task=? AND d=?", (p["id"], p["ub"]))}


@journal.atomic
def ensure(db, sid, n, k, w=1, l=0, ref=0, parent=None):
    """Находит задачу по параметрам или создаёт её с проверкой родительской связи.

    @param db Соединение SQLite с реестром.
    @param sid Номер вычислительной сессии.
    @param n Число вершин в колесе.
    @param k Степень вершины внутри колеса.
    @param w Число одинаковых слоёв.
    @param l Внешняя степень вершины в цилиндре.
    @param ref Идентификатор фиксированного колеса или ноль.
    @param parent Родительская задача в реестре.
    @return Строка реестра для заданных параметров.
    """
    existing = one(db, "SELECT * FROM tasks WHERE n=? AND k=? AND w=? AND l=? AND ref=?", n, k, w, l, ref)
    if existing:
        if parent is not None and (w == 1 or (not ref and not existing["parent"])):
            raise ValueError("Недопустимый родитель")
        domain(db, existing)
        if parent is not None and existing["parent"] not in (parent, None):
            raise ValueError("Не совпадает родитель задачи")
        if ref and parent and existing["parent"] is None:
            db.execute("UPDATE tasks SET parent=? WHERE id=?", (parent, existing["id"]))
            existing["parent"] = parent
            domain(db, existing)
            if existing["ub"] is not None:
                refresh(db, sid, dict(id=parent))
        return existing
    kind = "P" if w == 1 else ("R" if ref else "Q")
    h, cap = wheel(db, ref) if ref else (None, None)
    if kind == "Q":
        pt = task(db, parent)
        cap = pt["ub"]
    lb, cert = bound(n, k, w, l, cap, h)
    t = db.execute(
        """INSERT INTO tasks(kind,stage,n,k,w,l,ref,parent,lb,cert,reason,created,version,provisional)
    VALUES(?,?,?,?,?,?,?,?,?,?,?,?,?,?)""",
        (
            kind,
            1 if w == 1 else 2,
            n,
            k,
            w,
            l,
            ref,
            parent,
            lb,
            js(cert),
            "Ожидает построения",
            sid,
            __version__,
            int(kind == "Q" and not pt["proved"]),
        ),
    )
    new = task(db, t.lastrowid)
    domain(db, new)
    return new


def checkpoint(db, tid, key, data=None, seed=0):
    """Читает, записывает или удаляет состояние одной ветви поиска.

    None означает чтение. Непустая запись заменяет состояние, пустая удаляет его.

    @param db Соединение SQLite с реестром.
    @param tid Идентификатор задачи.
    @param key Вид поиска и идентификатор ветви.
    @param data None для чтения, непустые байты для записи, пустые для удаления.
    @param seed Начальное состояние генератора случайных чисел.
    """
    if data is None:
        journal.guard(db)
        row = one(db, "SELECT * FROM checkpoints WHERE task=? AND kind=?", tid, key)
        if not row:
            return b"", seed
        if row["version"] != __version__ or hashlib.sha256(row["state"]).digest() != row["checksum"]:
            raise ValueError("Версия или контрольная сумма контрольной точки не совпала")
        return row["state"], int(row["seed"])
    if data:
        db.execute(
            "INSERT OR REPLACE INTO checkpoints VALUES(?,?,?,?,?,?)",
            (tid, key, data, hashlib.sha256(data).digest(), __version__, str(seed)),
        )
    else:
        db.execute("DELETE FROM checkpoints WHERE task=? AND kind=?", (tid, key))


def changes(db, sid, t):
    """Сохраняет показатели задачи перед первым изменением за сессию.

    @param db Соединение SQLite с реестром.
    @param sid Номер вычислительной сессии.
    @param t Строка задачи из реестра.
    """
    db.execute(
        "INSERT OR IGNORE INTO changes VALUES(?,?,?,?,?,?,?)",
        (sid, t["id"], t["lb"], t["ub"], t["proved"], t["classes"], t["complete"]),
    )


def _update(db, sid, t, method, elapsed=0, stats=None, **kw):
    """Обновляет запись задачи и историю изменения границ.

    @param db Соединение SQLite с реестром.
    @param sid Номер вычислительной сессии.
    @param t Строка задачи из реестра.
    @param method Метод получения результата.
    @param elapsed Затраченное время в секундах.
    @param stats Показатели вычислительного пакета.
    @param kw Поля строки задачи, которые требуется заменить.
    """
    changes(db, sid, t)
    now = time.time()
    old = (t["lb"], t["ub"], t["proved"], t["complete"], t["classes"], t["provisional"])
    t.update(kw)
    t["proved"] = int(not t["provisional"] and t["ub"] == t["lb"])
    t["complete"] = int(t["complete"] and t["proved"])
    changed = old != (t["lb"], t["ub"], t["proved"], t["complete"], t["classes"], t["provisional"])
    if not changed and stats is None:
        return
    if changed:
        t["changed"] = now
    t["attempts"] += int(stats is not None)
    t["elapsed"] += elapsed
    t["nodes"] += (stats or {}).get("nodes", 0)
    t["steps"] += (stats or {}).get("steps", 0)
    t.update(touched=now, method=method)
    keys = "lb ub proved complete classes graphs implicit method elapsed attempts nodes steps cert reason changed touched provisional".split()
    db.execute(
        "UPDATE tasks SET " + ",".join(key + "=?" for key in keys) + " WHERE id=?",
        [t[key] for key in keys] + [t["id"]],
    )
    if changed or t["attempts"] % 100 == 1:
        db.execute(
            """INSERT INTO history(session,task,stamp,method,lb,ub,proved,complete,classes,elapsed,stats,cert)
                   VALUES(?,?,?,?,?,?,?,?,?,?,?,?)""",
            (
                sid,
                t["id"],
                now,
                method,
                t["lb"],
                t["ub"],
                t["proved"],
                t["complete"],
                t["classes"],
                t["elapsed"],
                js(stats),
                t["cert"],
            ),
        )


def _insert(db, sid, t, h, e, d, metrics):
    """Записывает представителя после проверки совпадений с уже сохранёнными классами.

    @param db Соединение SQLite с реестром.
    @param sid Номер вычислительной сессии.
    @param t Строка задачи из реестра.
    @param h Хорды фиксированного колеса в локальной нумерации.
    @param e Рёбра между слоями в сквозной нумерации.
    @param d Диаметр графа.
    @param metrics Распределение расстояний и показатели графа.
    """
    n, k, w, l = (t[x] for x in "nkwl")
    wid = t["ref"] or _remember_verified(db, n, k, h, d)
    hb = one(db, "SELECT h FROM wheels WHERE id=?", wid)["h"]
    eb = pack(n, k, w, l, e) if w > 1 else b""
    key = fingerprint(n, k, w, l, e, eb) if w > 1 else b""
    for row in db.execute("SELECT e FROM graphs WHERE task=? AND wheel=? AND key=?", (t["id"], wid, key)):
        # Даже при совпавшем хеше сравниваем математические ключи.
        if w == 1 or tuple(e) == unpack(n, k, w, l, row[0]):
            return wid, 0
    db.execute(
        "INSERT INTO graphs(task,wheel,e,d,checksum,stats,created,key) VALUES(?,?,?,?,?,?,?,?)",
        (t["id"], wid, eb, d, digest(n, k, w, l, hb, eb), js(metrics), sid, key),
    )
    return wid, 1


def lower(db, t, cap=None):
    """Сопоставляет расчётные ограничения с проверенными границами соседних задач.

    @param db Соединение SQLite с реестром.
    @param t Строка задачи из реестра.
    @param cap Верхнее ограничение на диаметр основания.
    @return Нижняя граница и список оснований для неё.
    """
    n, k, w, l = (t[x] for x in "nkwl")
    if t["ref"]:
        h, cap = wheel(db, t["ref"])
    else:
        h = None
    lb, cert = bound(n, k, w, l, cap, h)
    if w <= 2:
        if w == 1:
            another = one(
                db, "SELECT id,lb FROM tasks WHERE n=? AND w=1 AND k>? ORDER BY lb DESC LIMIT 1", n, k
            )
        else:
            another = one(
                db,
                "SELECT id,lb FROM tasks WHERE n=? AND k=? AND w=2 AND l>? AND ref=? ORDER BY lb DESC LIMIT 1",
                n,
                k,
                l,
                t["ref"],
            )
        if another and another["lb"] > lb:
            lb = another["lb"]
            cert.append(dict(id="monotone_k" if w == 1 else "monotone_l", v=1, source=another["id"], lb=lb))
    if lb < t["lb"] or (lb == t["lb"] and ("sat_rup" in t["cert"] or "exhaustion" in t["cert"])):
        return t["lb"], json.loads(t["cert"])
    return lb, cert


@lru_cache(maxsize=32)
def _static_lower(n, k, w, l, cap, h):
    """Кэшируем только число для неизменного H, без состояния конкретного реестра."""
    return bound(n, k, w, l, cap, h)[0]


@journal.atomic
def recheck_fixed(db, sid, t):
    """Повторно применяет новые правила к ранее опубликованной R без нового пакета."""
    t.update(task(db, t["id"]))
    if t["kind"] != "R" or t["proved"] or not t["ub"]:
        return
    h, cap = wheel(db, t["ref"])
    if _static_lower(t["n"], t["k"], t["w"], t["l"], cap, h) <= t["lb"]:
        return
    lb, cert = lower(db, t)
    if lb > t["ub"]:
        raise ValueError("Противоречие между границей и проверенным примером")
    if lb > t["lb"]:
        reason = "Пример достигает нижней границы" if lb == t["ub"] else "Поиск продолжается"
        _update(db, sid, t, "Повторная проверка границы", lb=lb, cert=js(cert), reason=reason)
        if t["parent"]:
            refresh(db, sid, dict(id=t["parent"]))


@journal.atomic
def refresh(db, sid, q, method="По родителям", elapsed=0, stats=None):
    """Заново вычисляет итог Q по актуальному состоянию реестра. Из входной строки берёт только номер.

    @param db Соединение SQLite с реестром.
    @param sid Номер вычислительной сессии.
    @param q Запись общей задачи Q.
    @param method Метод получения результата.
    @param elapsed Затраченное время в секундах.
    @param stats Показатели вычислительного пакета.
    """
    q.update(task(db, q["id"]))
    _refresh_checked(db, sid, q, method, elapsed, stats)


def _refresh_checked(db, sid, q, method, elapsed, stats):
    """Объединяет результаты для допустимых оснований с учётом незавершённых ветвей R.

    @param db Соединение SQLite с реестром.
    @param sid Номер вычислительной сессии.
    @param q Запись общей задачи Q.
    @param method Метод получения результата.
    @param elapsed Затраченное время в секундах.
    @param stats Показатели вычислительного пакета.
    """
    if q["kind"] != "Q":
        raise ValueError("Ожидалась сводная задача цилиндра")
    domain(db, q)
    p = task(db, q["parent"])
    lb, cert = lower(db, q, p["ub"])
    rows = db.execute(
        """SELECT r.*
        FROM tasks r JOIN wheels h ON h.id=r.ref
        WHERE r.parent=? AND h.d=? ORDER BY r.id""",
        (q["id"], p["ub"]),
    ).fetchall()
    current = parents(db, p)
    for r in rows:
        domain(db, r)
        if r["ref"] not in current:
            raise ValueError("R не принадлежит текущему каталогу P")
    ub = min((r["ub"] for r in rows if r["ub"] is not None), default=None)
    winners = [r for r in rows if r["ub"] == ub and ub is not None]
    valid = p["complete"] and {r["ref"] for r in rows} == current and rows
    if valid and min(r["lb"] for r in rows) > lb:
        lb = min(r["lb"] for r in rows)
        cert.append(dict(id="all_parents", v=1, parent=p["id"], count=len(rows), lb=lb))
    complete = bool(valid and ub and all(r["complete"] or r["lb"] > ub for r in rows))
    provisional = not p["proved"]
    if provisional:
        reason = "Условный результат для текущего лучшего колеса"
    elif ub is None:
        reason = "Ожидает проверенного цилиндра"
    elif lb == ub:
        reason = "Граница достигнута" if not complete else "Все оптимальные классы учтены"
    else:
        reason = "Глобальный интервал по оптимальным колёсам"
    _update(
        db,
        sid,
        q,
        method,
        elapsed,
        stats,
        lb=lb,
        ub=ub,
        provisional=int(provisional),
        classes=str(sum(int(r["classes"]) for r in winners)),
        graphs=sum(r["graphs"] for r in winners),
        implicit=int(any(r["implicit"] for r in winners)),
        complete=complete,
        reason=reason,
        cert=js(cert),
    )


@journal.atomic
def publish(db, sid, t, results, method, elapsed, stats, done=False, implicit=False):
    """Проверяет графы и основания завершения перебора перед публикацией пакета.

    @param db Соединение SQLite с реестром.
    @param sid Номер вычислительной сессии.
    @param t Строка задачи из реестра.
    @param results Найденные представители с проверенными метриками.
    @param method Метод получения результата.
    @param elapsed Затраченное время в секундах.
    @param stats Показатели вычислительного пакета.
    @param done Признак окончания перебора.
    @param implicit Признак задания каталога через перестановки.
    """
    from .solver import verified

    actual = task(db, t["id"])
    if any(
        t[x] != actual[x]
        for x in (
            "n",
            "k",
            "w",
            "l",
            "parent",
            "kind",
            "ref",
            "lb",
            "ub",
            "cert",
            "attempts",
            "complete",
            "graphs",
        )
    ):
        raise ValueError("Задача изменилась после подготовки публикации")
    t.update(actual)
    results = list(results)
    for item in results:
        if item != verified(*[t[x] for x in "nkwl"], *item[:3]):
            raise ValueError("Неверный канон или показатели публикации")
    _publish_checked(db, sid, t, results, method, elapsed, stats, done, implicit)


def _publish_checked(db, sid, t, results, method, elapsed, stats, done, implicit):
    """Применяет проверенный пакет в транзакции координатора.

    @param db Соединение SQLite с реестром.
    @param sid Номер вычислительной сессии.
    @param t Строка задачи из реестра.
    @param results Найденные представители с проверенными метриками.
    @param method Метод получения результата.
    @param elapsed Затраченное время в секундах.
    @param stats Показатели вычислительного пакета.
    @param done Признак окончания перебора.
    @param implicit Признак задания каталога через перестановки.
    """
    domain(db, t)
    if t["kind"] == "Q":
        raise ValueError("У Q допускается только агрегация проверенных R")
    if implicit and not done:
        raise ValueError("Для неявного каталога требуется основание полноты")
    if t["kind"] == "R":
        expected = wheel(db, t["ref"])[0]
        if any(tuple(h) != expected for h, e, d, metrics in results):
            raise ValueError("Подмена родительского колеса в R")
    if any(d != metrics.get("diameter") or (t["kind"] == "P" and e) for h, e, d, metrics in results):
        raise ValueError("Параметры публикации не соответствуют проверке")
    if t["complete"]:
        # Ранее подтверждённое множество замкнуто. Повторный свидетель
        # не меняет ни представление, ни полноту, ни основание.
        for h, e, d, _ in results:
            if d < t["ub"]:
                raise ValueError("Лучший граф противоречит закрытому минимуму")
            if d > t["ub"] or t["implicit"]:
                continue
            if t["ref"]:
                key = fingerprint(t["n"], t["k"], t["w"], t["l"], e)
                rows = db.execute("SELECT e FROM graphs WHERE task=? AND key=? AND d=?", (t["id"], key, d))
                found = any(unpack(t["n"], t["k"], t["w"], t["l"], r[0]) == tuple(e) for r in rows)
            else:
                key = fingerprint(t["n"], t["k"], 1, 0, h)
                rows = db.execute(
                    "SELECT g.wheel FROM graphs g JOIN wheels h ON h.id=g.wheel "
                    "WHERE g.task=? AND h.key=? AND g.d=?",
                    (t["id"], key, d),
                )
                found = any(wheel(db, r[0])[0] == tuple(h) for r in rows)
            if not found:
                raise ValueError("Новый класс противоречит полноте закрытого каталога")
        return
    ub = t["ub"]
    count = t["graphs"]
    for h, e, d, metrics in results:
        if ub is None or d <= ub:
            if ub is None or d < ub:
                count = 0
            _, added = _insert(db, sid, t, h, e, d, metrics)
            count += added
            ub = d
    # Новая конструкция может улучшить старую запись R, для которой с тех пор
    # появились дополнительные правила. Пересчёт не закрывает открытый перебор.
    if t["attempts"] and not done and method != "Конструкция":
        lb, cert = t["lb"], json.loads(t["cert"])
    else:
        lb, cert = lower(db, t)
    if done and not count:
        raise ValueError("Исчерпан непустой поиск без проверенного свидетеля")
    if done and ub >= lb:
        lb = ub
        rule = (
            "implicit"
            if implicit
            else (
                "singleton"
                if method == "Конструкция"
                else "isomorphism"
                if "mapping" in stats
                else "exhaustion"
            )
        )
        from . import coverage

        proof = dict(
            id=rule,
            v=1,
            lb=lb,
            task=t["id"],
            nodes=t["nodes"] + stats.get("nodes", 0),
            **{x: stats[x] for x in ("mapping", "source") if x in stats},
        )
        if rule == "exhaustion":
            parts = journal.parts(db, t["id"])
            proof.update(
                parts=[r[0] for r in parts],
                target=ub,
                partition_sha256=journal.digest(parts),
                nodes=sum(r[4] for r in parts),
            )
        elif journal.parts(db, t["id"]):
            # Незавершённый DFS заменён доказанной биекцией.
            for table in ("partitions", "branches", "checkpoints"):
                db.execute(f"DELETE FROM {table} WHERE task=?", (t["id"],))
        state = dict(t, lb=lb, ub=ub, complete=1, graphs=count, implicit=int(implicit), classes=str(count))
        coverage.validate(db, state, proof, lambda i: task(db, i))
        cert.append(proof)
    if ub is not None and lb > ub:
        raise ValueError("Противоречие между границей и проверенным примером")
    reason = (
        "Исчерпаны все классы"
        if done
        else ("Пример достигает нижней границы" if lb == ub else "Поиск продолжается")
    )
    if implicit:
        reason = "Точный неявный каталог перестановок"
    old = (t["ub"], t["proved"], t["complete"])
    _update(
        db,
        sid,
        t,
        method,
        elapsed,
        stats,
        lb=lb,
        ub=ub,
        classes=str(implicit_count(t["n"]) if implicit else count),
        graphs=count,
        complete=done or t["complete"],
        reason=reason,
        cert=js(cert),
        implicit=int(implicit),
    )
    if t["kind"] == "P" and old != (t["ub"], t["proved"], t["complete"]):
        for row in db.execute("SELECT * FROM tasks WHERE parent=?", (t["id"],)).fetchall():
            refresh(db, sid, dict(row))
    if t["kind"] == "R" and t["parent"]:
        refresh(db, sid, dict(id=t["parent"]), method, elapsed, stats)


def list_tasks(db, filters=None, limit=50, offset=0):
    """Выбирает страницу задач из одного проверенного снимка.

    @param db Соединение SQLite с реестром.
    @param filters Ограничения на поля задачи.
    @param limit Максимальное число возвращаемых строк.
    @param offset Число строк, пропускаемых с начала выборки.
    @return Число найденных задач и строки запрошенной страницы.
    """
    validate_read(db)
    filters = filters or {}
    where = []
    params = []
    for field in ("id", "n", "k", "w", "l", "stage", "ref", "parent", "kind", "complete"):
        if filters.get(field) not in ("", None):
            where.append(field + "=?")
            params.append(filters[field])
    if filters.get("proof") in ("proved", "open"):
        where.append("proved=?")
        params.append(int(filters["proof"] == "proved"))
    if not any(filters.get(f) for f in ("kind", "ref", "id", "parent")) and not filters.get("all"):
        where.append("(kind!='R' OR parent IS NULL)")
    where = " WHERE " + " AND ".join(where) if where else ""
    count = db.execute("SELECT count(*) FROM tasks" + where, params).fetchone()[0]
    rows = [
        dict(r)
        for r in db.execute(
            "SELECT * FROM tasks" + where + " ORDER BY n,k,w,l,ref LIMIT ? OFFSET ?",
            params + [limit, offset],
        )
    ]
    for t in rows:
        t["cert"] = json.loads(t["cert"])
        for key in ("proved", "complete", "provisional", "implicit"):
            t[key] = bool(t[key])
        t["confirmed"] = t["classes"] if t["proved"] else "0"
        t["assurance"] = "engine" if t["proved"] else "provisional" if t["provisional"] else "open"
    return dict(rows=rows, count=count)


def decode(db, row):
    """Восстанавливает представителя из записей колеса и добавленных рёбер.

    @param db Соединение SQLite с реестром.
    @param row Строка сохранённого графа.
    """
    t = task(db, row["task"])
    n, k, w, l = (t[x] for x in "nkwl")
    hb = one(db, "SELECT h FROM wheels WHERE id=?", row["wheel"])["h"]
    if digest(n, k, w, l, hb, row["e"]) != row["checksum"] or (w > 1 and row["wheel"] != t["ref"]):
        raise ValueError("Ошибка связи или контрольной суммы графа")
    h, diameter = wheel(db, row["wheel"])
    if w == 1 and (row["e"] or diameter != row["d"]):
        raise ValueError("Нарушена связь с колесом")
    e = unpack(n, k, w, l, row["e"]) if w > 1 else ()
    if (fingerprint(n, k, w, l, e, row["e"]) if w > 1 else b"") != row["key"]:
        raise ValueError("Неверный ключ графа")
    return dict(
        n=n,
        k=k,
        w=w,
        l=l,
        chords=h,
        external=e,
        diameter=row["d"],
        parent_id=row["wheel"] if w > 1 else None,
        wheel_id=row["wheel"],
        record_id=row["id"],
        task=row["task"],
        stats=json.loads(row["stats"]),
    )


def graph(db, id, index=0, *, class_key=None):
    """Находит представителя по номеру в явном или неявном каталоге.

    @param db Соединение SQLite с реестром.
    @param id Идентификатор задачи в реестре.
    @param index Номер класса с нуля.
    @param class_key Ожидаемый ключ класса для сверки после обновления каталога.
    @return Параметры, рёбра, диаметр и идентификаторы класса.
    """
    validate_read(db)
    if type(index) is not int and not (isinstance(index, str) and index.isascii() and index.isdigit()):
        raise ValueError("Номер класса должен быть целым")
    index = int(index)
    t = task(db, id)
    domain(db, t)
    query = t
    if not 0 <= index < int(t["classes"]):
        raise ValueError("Класс с таким номером не найден")
    original = index
    count = t["classes"]
    if t["kind"] == "Q":
        for row in db.execute(
            """SELECT r.* FROM tasks r JOIN wheels h ON r.ref=h.id JOIN tasks p ON p.id=?
                     WHERE r.parent=? AND h.d=p.ub AND r.ub=? ORDER BY r.id""",
            (t["parent"], id, t["ub"]),
        ):
            if index < int(row["classes"]):
                t = dict(row)
                break
            index -= int(row["classes"])
        else:
            raise ValueError("Нарушена связь Q и R")
    row = one(
        db,
        "SELECT * FROM graphs WHERE task=? AND d=? ORDER BY id LIMIT 1 OFFSET ?",
        t["id"],
        t["ub"],
        0 if t["implicit"] else index,
    )
    if not row:
        raise ValueError("Граф отсутствует в архиве")
    if query is not t:
        domain(db, t)
    if tuple(t[x] for x in "nkwl") != tuple(query[x] for x in "nkwl"):
        raise ValueError("Граф принадлежит другой области")
    result = decode(db, row)
    if t["implicit"]:
        result["external"] = virtual_at(t["n"], t["l"], index)
        result["stats"] = check(
            t["n"], t["k"], t["w"], t["l"], result["chords"], result["external"], t["ub"]
        )
        result["record_id"] = None
    else:
        from .solver import verified

        h, e, d, metrics = verified(
            *[query[x] for x in "nkwl"], result["chords"], result["external"], query["ub"]
        )
        if (h, e) != (result["chords"], result["external"]) or json.loads(js(metrics)) != result["stats"]:
            raise ValueError("Неверная разметка или показатели класса")
    key = journal.digest([1, [query[x] for x in "nkwl"], result["chords"], result["external"]])
    if class_key is not None and key != class_key:
        raise ValueError("Каталог изменился. Обновите просмотр графа перед экспортом")
    return dict(
        result,
        index=str(original),
        count=count,
        query_id=id,
        class_key=key,
        local_index=str(index),
        numbering="GRE1",
    )


def totals(db):
    """Сводит показатели реестра по задачам, графам и состоянию каталогов.

    @param db Соединение SQLite с реестром.
    """
    validate_read(db)
    t = one(
        db,
        """SELECT COUNT(*) tasks,coalesce(SUM(proved),0) proved,coalesce(SUM(complete),0) complete
                FROM tasks WHERE kind!='R' OR parent IS NULL""",
    )
    t["graphs"] = db.execute("SELECT COUNT(*) FROM graphs").fetchone()[0]
    t["classes"] = str(
        sum(int(a[0]) for a in db.execute("SELECT classes FROM tasks WHERE proved AND kind!='Q'"))
    )
    t["open"] = t["tasks"] - t["proved"]
    return t


def delta(db, sid):
    """Сравнивает текущее состояние задач с началом сессии.

    @param db Соединение SQLite с реестром.
    @param sid Номер вычислительной сессии.
    """
    t = one(
        db,
        """SELECT count(*) processed,coalesce(sum(t.proved>c.proved),0) proved,
        coalesce(sum(t.ub<coalesce(c.ub,(SELECT h.ub FROM history h
        WHERE h.session=c.session AND h.task=c.task AND h.ub IS NOT NULL ORDER BY h.id LIMIT 1))
        AND NOT t.provisional),0) upper,coalesce(sum(t.lb>c.lb),0) lower,
        coalesce(sum(t.complete>c.complete),0) complete
        FROM changes c JOIN tasks t ON t.id=c.task WHERE c.session=? AND (t.kind!='R' OR t.parent IS NULL)""",
        sid,
    )
    t["tasks"] = db.execute(
        "SELECT count(*) FROM tasks WHERE created=? AND (kind!='R' OR parent IS NULL)", (sid,)
    ).fetchone()[0]
    t["graphs"] = db.execute("SELECT count(*) FROM graphs WHERE created=?", (sid,)).fetchone()[0]
    t["improved"] = t["lower"] + t["upper"]
    t["classes"] = str(
        sum(
            max(0, (int(a) if b else 0) - (int(c) if d else 0))
            for a, b, c, d in db.execute(
                """SELECT t.classes,t.proved,c.classes,c.proved FROM changes c JOIN tasks t ON t.id=c.task
           WHERE c.session=? AND t.kind!='Q'""",
                (sid,),
            )
        )
    )
    return t
