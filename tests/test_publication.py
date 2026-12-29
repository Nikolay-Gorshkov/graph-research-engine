"""Причины отказа и парные положительные контроли. Все изменения только в тестовых БД."""

import json
import sqlite3
from contextlib import closing

import pytest

from engine import archive as a
from engine import audit, codec, export, journal, planner, solver
from engine.control import Controller

## Первое из двух оптимальных оснований при N = 6, K = 3.
H0 = ((0, 2), (1, 4), (3, 5))
## Основание с тремя противоположными хордами.
H1 = ((0, 3), (1, 4), (2, 5))
## Контрольное паросочетание между двумя копиями H0.
E = ((0, 6), (1, 7), (2, 9), (3, 8), (4, 11), (5, 10))


@pytest.fixture
def db():
    """Создаёт изолированную базу для проверки публикации."""
    with closing(sqlite3.connect(":memory:")) as conn:
        conn.row_factory = sqlite3.Row
        conn.execute("PRAGMA foreign_keys=ON")
        conn.executescript(a.SCHEMA)
        conn.execute("INSERT INTO sessions(id,started,status) VALUES(1,'test','running')")
        yield conn


def start(db, n=6, k=3, w=2, l=1, **overrides):
    """Регистрирует тестовую область поиска в новой сессии.

    @param db Соединение SQLite с реестром.
    @param n Число вершин в колесе.
    @param k Степень вершины внутри колеса.
    @param w Число одинаковых слоёв.
    @param l Внешняя степень вершины в цилиндре.
    @param overrides Переопределения настроек запуска.
    """
    cfg = planner.validate_config(
        dict(n=n, k=k, w=w, l=l, strategy="catalog", engine="exact", stage="wheel" if w == 1 else "both")
        | overrides
    )
    planner.Grid(cfg).fill(db, 1, 0, 10)
    return cfg


def batch(db, cfg):
    """Выполняет один пакет планировщика.

    @param db Соединение SQLite с реестром.
    @param cfg Проверенные параметры сессии.
    """
    return solver.expand(db, planner.select(db, 1, cfg, 1000, 3), 3)


def finish(db, cfg):
    """Доводит выдачу пакетов до завершения.

    @param db Соединение SQLite с реестром.
    @param cfg Проверенные параметры сессии.
    """
    for _ in range(500):
        jobs = batch(db, cfg)
        if not jobs:
            audit.audit(db)
            return
        for job in jobs:
            solver.commit(db, 1, job, solver.work(job))
    pytest.fail("Превышено число пакетов тестовой задачи")


def test_st01_partial_even_if_resealed(db):
    """Выявляет неполную публикацию после повторного вычисления контрольных сумм.

    @param db Соединение SQLite с реестром.
    """
    p = a.ensure(db, 1, 6, 3)
    a.publish(db, 1, p, [solver.verified(6, 3, 1, 0, H0, ())], "пример", 0, {})
    q = a.ensure(db, 1, 6, 3, 2, 1, 0, p["id"])
    r = a.ensure(db, 1, 6, 3, 2, 1, a.remember(db, 6, 3, H0, 2), q["id"])
    a.publish(db, 1, r, [solver.verified(6, 3, 2, 1, H0, E)], "пример", 0, {})
    for t in (p, r):
        assert t["proved"] and not t["complete"]
        with pytest.raises(ValueError, match="пропущен"):
            a.publish(db, 1, dict(t), [], "Исчерпано", 0, {}, True)
        with journal.transaction(db):
            db.execute("UPDATE tasks SET complete=1 WHERE id=?", (t["id"],))
        with pytest.raises(ValueError, match="основания полноты"):
            audit.audit(db, q["id"])
        with journal.transaction(db):
            db.execute("UPDATE tasks SET complete=0 WHERE id=?", (t["id"],))
        audit.audit(db, q["id"])


@pytest.mark.parametrize(
    "column,value", [("l", 1), ("k", 2), ("n", 6), ("w", 3), ("ref", 999), ("version", "other")]
)
def test_sto02_db_and_read(db, column, value):
    """Сверяет реакцию чтения и полного аудита на изменённое поле.

    @param db Соединение SQLite с реестром.
    @param column Имя изменяемого столбца.
    @param value Новое значение изменяемого поля.
    """
    finish(db, start(db, 4, 3, 2, 4))
    q = a.one(db, "SELECT * FROM tasks WHERE kind='Q'")
    assert q["classes"] == "1" and a.graph(db, q["id"])["diameter"] == 1
    db.execute(f"UPDATE tasks SET {column}=? WHERE id=?", (value, q["id"]))
    for fn in (
        lambda: a.graph(db, q["id"]),
        lambda: audit.audit(db, q["id"]),
        lambda: a.list_tasks(db),
        lambda: export.table(db, "csv"),
        lambda: audit.audit(db),
    ):
        with pytest.raises(ValueError):
            fn()


def test_sto01_canonical_records(db):
    """Проверяет требование каноничности сохранённых графов.

    @param db Соединение SQLite с реестром.
    """
    finish(db, start(db, 4, 3, implicit=False))
    r = a.one(db, "SELECT * FROM tasks WHERE kind='R'")
    assert r["complete"] and r["classes"] == "17"
    g = a.graph(db, r["id"], 0)
    item = solver.verified(4, 3, 2, 1, g["chords"], g["external"])
    a.publish(db, 1, r, [item], "повтор", 0, {})
    assert len({a.graph(db, r["id"], i)["class_key"] for i in range(17)}) == 17
    b = codec.pack(4, 3, 2, 1, tuple((i, i + 4) for i in range(4)))
    with pytest.raises(ValueError):
        codec.unpack(4, 3, 2, 1, b[:3] + b"\0" + b[3:])
    audit.audit(db, replay=True)


def test_implicit_repeat(db):
    """Проверяет повторную публикацию неявного каталога.

    @param db Соединение SQLite с реестром.
    """
    finish(db, start(db, 4, 3))
    r = a.one(db, "SELECT * FROM tasks WHERE kind='R'")
    q = a.task(db, r["parent"])

    def views():
        """Снимает состояние связанных таблиц для сравнения до и после операции."""
        return {a.graph(db, q["id"], i)["class_key"] for i in range(17)}

    before = views()
    for i in (0, 16):
        g = a.graph(db, q["id"], i)
        a.publish(db, 1, r, [solver.verified(4, 3, 2, 1, g["chords"], g["external"])], "повтор", 0, {})
    assert len(before) == 17 and views() == before
    assert a.task(db, r["id"]) == r and a.task(db, q["id"]) == q
    audit.audit(db)


@pytest.mark.parametrize("change", ["parent", "both", "lower", "empty", "metrics", "origin"])
def test_worker_context(db, change):
    """Проверяет связь ответа работника с исходным заданием.

    @param db Соединение SQLite с реестром.
    @param change Изменение проверяемой записи.
    """
    cfg = planner.validate_config(dict(n=6, k=3, w=2, l=1, engine="exact", strategy="catalog"))
    t = a.ensure(db, 1, 6, 3, 2, 1, a.remember(db, 6, 3, H0, 2))
    a.publish(db, 1, t, [solver.verified(6, 3, 2, 1, H0, E)], "пример", 0, {})
    job = solver.prepare(db, 1, t, cfg, 1000)
    other = dict(job)
    if change in ("parent", "both", "origin"):
        other["h"] = H1
        if change != "parent":
            other["expected_h"] = H1
    if change == "lower":
        other["t"] = dict(job["t"], ub=1)
    with pytest.raises(ValueError):
        out = solver.work(other)
        if change == "empty":
            out["results"] = []
        if change == "metrics":
            out["results"][0][3]["radius"] = 999
        solver.commit(db, 1, job if change == "origin" else other, out)
    assert a.task(db, t["id"]) == t
    solver.commit(db, 1, job, solver.work(job))
    assert a.task(db, t["id"])["classes"] == "21"
    audit.audit(db, replay=True)


@pytest.mark.parametrize(
    "change", ["DELETE FROM branches WHERE length=3", "UPDATE branches SET done=1 WHERE length=3"]
)
def test_st03_branch_state(db, change):
    """Обнаруживает несоответствие состояния ветви и подтверждённого пакета.

    @param db Соединение SQLite с реестром.
    @param change Изменение проверяемой записи.
    """
    cfg = start(db, 10, 3, 1, 0, nodes=1)
    for _ in range(2):
        for j in batch(db, cfg):
            solver.commit(db, 1, j, solver.work(j))
    assert db.execute("SELECT done,visits FROM branches WHERE length=3").fetchone()[:] == (0, 1)
    db.execute("SAVEPOINT broken")
    with journal.transaction(db):
        db.execute(change)
    for fn in (lambda: audit.audit(db), lambda: batch(db, cfg)):
        with pytest.raises(ValueError, match="ветв|длин"):
            fn()
    db.execute("ROLLBACK TO broken")
    db.execute("RELEASE broken")
    finish(db, dict(cfg, nodes=50000))
    assert a.task(db, 1)["classes"] == "27"


def test_repeat_lost_packet_and_rollback(db):
    """Проверяет повторную выдачу задания и откат ошибочной публикации.

    @param db Соединение SQLite с реестром.
    """
    cfg = start(db, 10, 3, 1, 0, nodes=1)
    j = batch(db, cfg)[0]
    solver.commit(db, 1, j, solver.work(j))
    jobs = batch(db, cfg)
    later = jobs[-1]
    packet = solver.work(later)
    for job in jobs[:-1]:
        solver.commit(db, 1, job, solver.work(job))
    assert not a.task(db, 1)["complete"]
    solver.commit(db, 1, later, packet)
    with pytest.raises(ValueError, match="пакет"):
        solver.commit(db, 1, later, packet)
    audit.audit(db)
    finish(db, dict(cfg, nodes=20000))
    assert a.task(db, 1)["classes"] == "27"


def test_resume_scope(tmp_path):
    """Проверяет неизменность области поиска при продолжении.

    @param tmp_path Временный каталог теста.
    """
    c = Controller(tmp_path)
    try:
        c.start(dict(n="6", k=3, w=2, l=1, seconds=15, strategy="catalog"))
        assert c.wait(8) == "completed", c.message
        with pytest.raises(ValueError, match="область"):
            c.start(dict(n=8), resume=True)
        with pytest.raises(ValueError, match="области"):
            c.control("resume", n=8)
        c.start(dict(n="6-6,6", threads=1, seconds=18), resume=True)
        assert c.wait(8) == "completed"
        assert c.sid == 1 and c.config["threads"] == 1
    finally:
        c.close()
    with a.writer(tmp_path) as db, db:
        db.execute("DELETE FROM scope WHERE session=1 AND task=1")
    with pytest.raises(ValueError, match="состава сессии"):
        Controller(tmp_path)


def test_par02_mixed_checkpoint(db):
    """Выявляет сочетание контрольных точек разных ветвей.

    @param db Соединение SQLite с реестром.
    """
    cfg = start(db, 6, 3, 1, 0, nodes=1, batch=1)
    points = []
    for _ in range(6):
        j = batch(db, cfg)[0]
        solver.commit(db, 1, j, solver.work(j))
        points.append(a.checkpoint(db, 1, "exact"))
    assert points[1] != points[5]
    with journal.transaction(db):
        a.checkpoint(db, 1, "exact", *points[1])
    with pytest.raises(ValueError, match="фронт"):
        audit.audit(db)


def test_reader_new_transaction(tmp_path):
    """Проверяет обновление снимка после перехода к новой транзакции.

    @param tmp_path Временный каталог теста.
    """
    with a.writer(tmp_path) as db, db:
        p = a.ensure(db, None, 6, 3)
        a.publish(db, None, p, [solver.verified(6, 3, 1, 0, H0, ())], "пример", 0, {})
    with closing(a.connect(tmp_path)) as rd:
        assert not a.list_tasks(rd)["rows"][0]["complete"]
        rd.execute("COMMIT")
        with a.writer(tmp_path) as other, other, journal.transaction(other):
            other.execute("UPDATE tasks SET complete=1")
        rd.execute("BEGIN")
        with pytest.raises(ValueError, match="основания полноты"):
            a.list_tasks(rd)


def test_ex01_edited_partition(db):
    """Обнаруживает изменение сохранённого разбиения перебора.

    @param db Соединение SQLite с реестром.
    """
    finish(db, start(db, 10, 3, 1, 0))
    p = a.task(db, 1)
    cert = json.loads(p["cert"])
    proof = next(c for c in cert if c["id"] == "exhaustion")
    proof["target"] += 1
    with journal.transaction(db):
        db.execute("UPDATE tasks SET cert=? WHERE id=1", (json.dumps(cert),))
    with pytest.raises(ValueError, match="порога"):
        audit.audit(db)


@pytest.mark.parametrize("index", [0.5, True, False, "0", None])
def test_virtual_types(index):
    """Проверяет типы допускаемых номеров неявного каталога.

    @param index Номер класса с нуля.
    """
    with pytest.raises(ValueError):
        codec.virtual_at(4, 1, index)
    for l in (1, 3):
        edges = list(codec.virtual_at(4, l, 0))
        edges[0] = (index, edges[0][1])
        with pytest.raises(ValueError):
            codec.virtual_rank(4, l, edges)


def test_virtual_reference(db):
    """Сверяет ссылку на представителя неявного каталога.

    @param db Соединение SQLite с реестром.
    """
    finish(db, start(db, 4, 3))
    q = a.one(db, "SELECT * FROM tasks WHERE kind='Q'")
    g = a.graph(db, q["id"], 6)
    assert export.read(export.encode(g, "json"), "json")["class_key"] == g["class_key"]
    for change in (
        dict(parent_id=99),
        dict(local_index="0"),
        dict(numbering="v0"),
        dict(class_key="other"),
    ):
        with pytest.raises(ValueError):
            export.read(export.encode(g | change, "json"), "json")


def test_rederive_q_from_registry(db):
    """Требует пересчёта Q по актуальным строкам реестра.

    @param db Соединение SQLite с реестром.
    """
    p = a.ensure(db, 1, 6, 3)
    a.publish(db, 1, p, [solver.verified(6, 3, 1, 0, H1, ())], "пример", 0, {})
    q = a.ensure(db, 1, 6, 3, 2, 1, 0, p["id"])
    r = a.ensure(db, 1, 6, 3, 2, 1, a.remember(db, 6, 3, H1, 2), q["id"])
    e = tuple((i, i + 6) for i in range(6))
    a.publish(db, 1, r, [solver.verified(6, 3, 2, 1, H1, e)], "пример", 0, {})
    q = a.task(db, q["id"])
    assert q["ub"] == 3 and q["lb"] == 2
    a.refresh(db, 1, dict(q, lb=3, cert=a.js([dict(id="moore", v=1, lb=3)])))
    after = a.task(db, q["id"])
    assert not after["proved"] and after["lb"] == 2
    audit.audit(db, q["id"])


def test_attach_existing_result_to_q(db):
    """Подключает ранее решённую локальную задачу к общей.

    @param db Соединение SQLite с реестром.
    """
    p = a.ensure(db, 1, 6, 3)
    a.publish(db, 1, p, [solver.verified(6, 3, 1, 0, H0, ())], "пример", 0, {})
    ref = a.remember(db, 6, 3, H0, 2)
    r = a.ensure(db, 1, 6, 3, 2, 1, ref)
    item = solver.verified(6, 3, 2, 1, H0, E)
    a.publish(db, 1, r, [item], "пример", 0, {})
    q = a.ensure(db, 1, 6, 3, 2, 1, 0, p["id"])
    assert q["ub"] is None
    joined = a.ensure(db, 1, 6, 3, 2, 1, ref, q["id"])
    assert joined["id"] == r["id"] and joined["parent"] == q["id"]
    current = a.task(db, q["id"])
    assert current["ub"] == 2 and current["classes"] == "1" and not current["complete"]
    a.publish(db, 1, joined, [item], "повтор", 0, {})
    a.refresh(db, 1, q)
    assert q == a.task(db, q["id"]) and q["classes"] == "1"
    audit.audit(db)


def test_terminal_state_rejected(db):
    """Отклоняет сообщение о завершении с непустой точкой продолжения.

    @param db Соединение SQLite с реестром.
    """
    job = batch(db, start(db, 4, 3, 1, 0))[0]
    packet = solver.work(job)
    assert packet["done"] and not packet["state"]
    invalid = dict(packet, state=b"unfinished")
    invalid["receipt"] = solver._receipt(job, invalid)
    with pytest.raises(ValueError, match="состояни"):
        solver.commit(db, 1, job, invalid)
    assert not a.task(db, job["t"]["id"])["complete"]
    solver.commit(db, 1, job, packet)
    assert audit.audit(db)["states"] == 0


def test_branch_closure_keeps_neighbor_frontiers(db):
    """Проверяет сохранность соседних состояний после завершения одной ветви.

    @param db Соединение SQLite с реестром.
    """
    cfg = start(db, 10, 3, 1, 0, nodes=1)
    for _ in range(3):
        for job in batch(db, cfg):
            solver.commit(db, 1, job, solver.work(job))
    cfg["nodes"] = 50000
    jobs = batch(db, cfg)
    points = {ell: a.checkpoint(db, 1, f"exact:{ell}") for ell in (3, 4, 5)}
    assert {j["anchor_length"] for j in jobs} == points.keys()
    assert all(state for state, _ in points.values())
    for job in jobs:
        packet = solver.work(job)
        assert packet["done"]
        solver.commit(db, 1, job, packet)
        closed = job["anchor_length"]
        del points[closed]
        assert a.checkpoint(db, 1, f"exact:{closed}") == (b"", 0)
        for ell, expected in points.items():
            assert a.checkpoint(db, 1, f"exact:{ell}") == expected
        assert audit.audit(db)["states"] == len(points)
    assert a.task(db, 1)["classes"] == "27"


def test_implicit_replaces_open_dfs(db):
    """Проверяет замену незавершённого обхода неявным каталогом.

    @param db Соединение SQLite с реестром.
    """
    cfg = start(db, 4, 3, implicit=False, nodes=1)
    for _ in range(3):
        for job in batch(db, cfg):
            solver.commit(db, 1, job, solver.work(job))
    r = a.one(db, "SELECT * FROM tasks WHERE kind='R'")
    assert journal.parts(db, r["id"]) and a.checkpoint(db, r["id"], "exact")[0]
    finish(db, dict(cfg, implicit=True))
    closed = a.task(db, r["id"])
    assert closed["complete"] and closed["implicit"] and closed["classes"] == "17"
    assert not journal.parts(db, r["id"]) and audit.audit(db)["states"] == 0


def test_replica_checkpoints_are_independent(db):
    """Сверяет раздельное хранение точек продолжения независимых траекторий.

    @param db Соединение SQLite с реестром.
    """
    cfg = start(db, 10, 3, 1, 0, engine="anneal", steps=2)
    (first,) = batch(db, cfg)
    solver.commit(db, 1, first, solver.work(first))
    jobs = batch(db, cfg)
    assert len(jobs) == 3
    states = {}
    for job in jobs:
        packet = solver.work(job)
        key = job.get("replica", job["key"])
        assert key not in states and packet["state"]
        states[key] = packet["state"], job["seed"]
        solver.commit(db, 1, job, packet)
    for key, expected in states.items():
        assert a.checkpoint(db, 1, key) == expected
    assert audit.audit(db)["states"] == 3


@pytest.mark.parametrize("method", ["joint-anneal", "q_sat"])
def test_joint_witness_goes_to_its_own_r(db, method, monkeypatch):
    """Проверяет выбор правильной ветви R для совместно найденного графа.

    @param db Соединение SQLite с реестром.
    @param method Метод получения результата.
    """
    # Проверяем именно совместный поиск, который теперь можно обойти
    # с помощью готового решения на другом оптимальном основании.
    monkeypatch.setattr("engine.prism.applies", lambda *args: False)
    # Прежняя ветвь R остаётся открытой до передачи результата.
    monkeypatch.setattr("engine.prism.fixed", lambda adj: None)
    p = a.ensure(db, 1, 6, 3)
    a.publish(db, 1, p, [solver.verified(6, 3, 1, 0, H1, ())], "пример", 0, {})
    q = a.ensure(db, 1, 6, 3, 2, 1, 0, p["id"])
    r = a.ensure(db, 1, 6, 3, 2, 1, a.remember(db, 6, 3, H1, 2), q["id"])
    initial = solver.verified(6, 3, 2, 1, H1, tuple((i, i + 6) for i in range(6)))
    is_sat = method == "q_sat"
    for _ in range(1 if is_sat else 2):
        a.publish(db, 1, r, [initial], "пример", 0, {})
    cfg = planner.validate_config(
        dict(n=6, k=3, w=2, l=1, engine="auto" if is_sat else "anneal", strategy="proof", steps=250, seed=1)
    )
    q = a.task(db, q["id"])
    assert q["ub"] == 3 and not q["proved"]
    job = solver.prepare(db, 1, q, cfg, 1000)
    assert job["key"] == method
    packet = solver.work(job)
    assert packet["results"][0][0] == H0
    if not is_sat:
        with pytest.raises(ValueError, match="сводная задача"):
            solver.commit(db, 1, dict(job, q=dict(q, id=p["id"])), packet)
        assert a.task(db, q["id"]) == q
    solver.commit(db, 1, job, packet)
    current = a.task(db, q["id"])
    assert current["proved"] and not current["complete"] and current["ub"] == 2
    assert a.task(db, p["id"])["classes"] == "2"
    assert a.graph(db, current["id"])["chords"] == H0
    saved = a.graph(db, r["id"])
    assert saved["chords"] == H1 and saved["diameter"] == 3
    target = a.one(db, "SELECT * FROM tasks WHERE parent=? AND ref!=?", q["id"], r["ref"])
    assert target["method"] == ("Совместная SAT-модель" if is_sat else "Совместный поиск")
    assert target["ub"] == 2 and target["classes"] == "1"
    assert audit.audit(db)["artifacts"] == int(is_sat)
