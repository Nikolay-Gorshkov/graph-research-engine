"""Проверка цепочек доказательств и сертификатов на базе SQLite в памяти."""

import hashlib
import json
import sqlite3
import zlib

import pytest

from engine import archive, audit, evidence, rules, sat, solver, verify
from engine.journal import transaction

## Хорды полного графа порядка четыре.
K4 = ((0, 2), (1, 3))
## Хорды контрольного кубического графа на восьми вершинах.
CUBIC = ((0, 2), (1, 3), (4, 6), (5, 7))


@pytest.fixture
def db():
    """Создаёт пустой реестр для проверки происхождения границ."""
    conn = sqlite3.connect(":memory:")
    conn.row_factory = sqlite3.Row
    conn.execute("PRAGMA foreign_keys=ON")
    conn.executescript(archive.SCHEMA)
    conn.execute("INSERT INTO sessions(id,started,status) VALUES(1,'test','running')")
    try:
        yield conn
    finally:
        conn.close()


def attach(db, t, artifact):
    """Связывает тестовое свидетельство с задачей.

    @param db Соединение SQLite с реестром.
    @param t Строка задачи из реестра.
    @param artifact Двоичное свидетельство GRE-SAT1.
    """
    digest = hashlib.sha256(artifact).digest()
    db.execute(
        "INSERT INTO artifacts(task,kind,digest,data) VALUES(?,'sat',?,?)",
        (t["id"], digest, artifact),
    )
    return digest.hex()


def set_limits(db, t, cert):
    """Подменяет основание границы для последующей повторной проверки.

    @param db Соединение SQLite с реестром.
    @param t Строка задачи из реестра.
    @param cert Проверяемое обоснование границы.
    """
    lb = max(c["lb"] for c in cert)
    db.execute(
        "UPDATE tasks SET lb=?,proved=(ub IS ? AND provisional=0),cert=? WHERE id=?",
        (lb, lb, json.dumps(cert), t["id"]),
    )


def cubic_case(db):
    """Создаёт контрольную задачу с кубическим основанием.

    @param db Соединение SQLite с реестром.
    """
    t = archive.ensure(db, 1, 8, 3)
    sample = solver.verified(8, 3, 1, 0, CUBIC, ())
    archive.publish(db, 1, t, [sample], "контроль", 0, {})
    assert (t["lb"], t["ub"], t["proved"]) == (2, 3, 0)
    audit.audit(db, t["id"])
    return t


@pytest.mark.parametrize(
    "cert",
    [
        [dict(id="moore", v=1, lb=3)],
        [dict(id="moore", v=2, lb=2)],
        [dict(id="moore", v=1, lb=2), dict(id="missing_rule", v=1, lb=2)],
        [dict(id="moore", v=1, lb=2), dict(id="moore", v=1, lb=1)],
    ],
)
def test_st02_rederive(db, cert):
    """Проверяет повторный вывод границы по сохранённым полям.

    @param db Соединение SQLite с реестром.
    @param cert Проверяемое обоснование границы.
    """
    t = cubic_case(db)
    with transaction(db):
        set_limits(db, t, cert)
    with pytest.raises(ValueError):
        audit.audit(db, t["id"])


@pytest.mark.parametrize("bounds", [[3], [3, 2], [2, 3]])
def test_sat01_check_every_link(db, bounds):
    """Требует проверки каждой ссылки на свидетельство решателя.

    @param db Соединение SQLite с реестром.
    @param bounds Испытуемый набор границ.
    """
    t = cubic_case(db)
    artifact = sat.solve(8, 3, target=1, ms=2000)["artifact"]
    assert sat.replay(artifact)["status"] == "UNSAT"
    with transaction(db):
        sha = attach(db, t, artifact)
        set_limits(db, t, [dict(id="sat_rup", v=1, lb=b, digest=sha) for b in bounds])
    with pytest.raises(ValueError, match="Неверный порог SAT"):
        audit.audit(db, t["id"])


@pytest.mark.parametrize("cap", [0, -1, 4, 1.0, True])
def test_b_cap_invalid(cap):
    """Проверяет недопустимые пределы диаметра основания.

    @param cap Верхнее ограничение на диаметр основания.
    """
    assert rules.bound(4, 3, 2, 1, 1, K4)[0] == rules.bound(4, 3, 2, 1, h=K4)[0] == 2
    with pytest.raises(ValueError):
        rules.bound(4, 3, 2, 1, cap, K4)


def test_b_cap_wrong_scope():
    """Запрещает предел, не охватывающий указанное колесо."""
    assert verify.check(8, 3, 1, 0, CUBIC)["diameter"] == 3
    with pytest.raises(ValueError):
        rules.bound(8, 3, 2, 1, 2, CUBIC)
    with pytest.raises(ValueError):
        rules.bound(8, 3, 2, 1, 1)
    # Отдельный SAT-запрос с недостижимым порогом правомерен.
    assert sat.solve(8, 3, 2, 1, cap=1, target=3, ms=2000)["status"] == "UNSAT"


def test_b_dual_orientation():
    """Сравнивает дополнения при смене ориентации записи пары."""
    h = [(2, 0), (1, 4), (3, 5)]
    other = rules.dual(6, h)
    assert len(other) == 6 and rules.dual(6, [(v, u) for u, v in h[::-1]]) == other
    assert rules.dual(6, other) == [(0, 2), (1, 4), (3, 5)]


@pytest.mark.parametrize("edges", [[(2, 0), (0, 2)], [(0, 1)], [(5, 0)], [(6, 3)], [(4, 4)]])
def test_b_dual_domain(edges):
    """Проверяет, что дополнение определено только для допустимых хорд.

    @param edges Неориентированные рёбра в нумерации с нуля.
    """
    with pytest.raises(ValueError):
        rules.dual(6, edges)


@pytest.mark.parametrize("graph", [[], [set()], [set(), set()]])
def test_met01_domain(graph):
    """Проверяет область определения показателей расстояния.

    @param graph Проверяемая структура смежности.
    """
    assert verify.metrics([{1}, {0}])["average"] == 1
    with pytest.raises(ValueError):
        verify.metrics(graph)


def artifact_with(payload):
    """Собирает тестовый артефакт с указанным содержимым.

    @param payload Двоичная часть записи.
    """
    return b"GRE-SAT1\n" + zlib.compress(json.dumps(payload).encode())


def rup_payload():
    """Готовит короткий вывод противоречия для тестирования разбора."""
    artifact = sat.solve(8, 3, target=1, ms=2000)["artifact"]
    assert sat.replay(artifact)["verified"]
    return json.loads(zlib.decompress(artifact[9:]))


@pytest.mark.parametrize(
    "suffix", ["invalid suffix", "d 0", "d 1", "d 0 1 0", "d 999999 0", "d -0 0", "0", "1 0"]
)
def test_sat02_reject_bad_end(suffix):
    """Проверяет отклонение лишних данных после конца вывода.

    @param suffix Данные, дописанные к свидетельству.
    """
    payload = rup_payload()
    payload["proof"].append(suffix)
    result = sat.replay(artifact_with(payload))
    assert not result["verified"] and result["status"] == "UNKNOWN"
    assert result["stats"]["contradiction"] and result["stats"]["format_error_line"] == len(
        payload["proof"]
    )


def test_sat02_deletion_after_end_and_missing_contradiction():
    """Проверяет завершение вывода пустым дизъюнктом."""
    payload = rup_payload()
    payload["proof"].append("d 1 0")
    assert sat.replay(artifact_with(payload))["verified"]
    payload["proof"].remove("0")
    assert not sat.replay(artifact_with(payload))["verified"]


def recheck(db, t):
    """Перепроверяет основания границ отдельно от обхода всего архива.

    @param db Соединение SQLite с реестром.
    @param t Строка задачи из реестра.
    """
    return evidence.validate(db, archive.task(db, t["id"]), lambda key: archive.task(db, key))


@pytest.mark.parametrize("links", [1, 2])
def test_sat01_correct_reference(db, links):
    """Сверяет корректные ссылки с областью исходного доказательства.

    @param db Соединение SQLite с реестром.
    @param links Ссылки на свидетельства решателя.
    """
    t = cubic_case(db)
    with transaction(db):
        sha = attach(db, t, sat.solve(8, 3, target=1, ms=2000)["artifact"])
        set_limits(db, t, [dict(id="sat_rup", v=1, lb=2, digest=sha)] * links)
    assert recheck(db, t) == 1
    assert audit.audit(db, t["id"])["artifacts"] == 1


def test_sat01_false_link_to_sat_and_missing(db):
    """Отклоняет ссылку на положительный ответ или отсутствующее доказательство.

    @param db Соединение SQLite с реестром.
    """
    t = cubic_case(db)
    with transaction(db):
        sha = attach(db, t, sat.solve(8, 3, target=2, ms=2000)["artifact"])
        set_limits(db, t, [dict(id="sat_rup", v=1, lb=3, digest=sha)])
    with pytest.raises(ValueError, match="Неверный порог SAT"):
        recheck(db, t)
    with transaction(db):
        set_limits(db, t, [dict(id="sat_rup", v=1, lb=3, digest="0" * 64)])
    with pytest.raises(ValueError, match="Потерян артефакт"):
        recheck(db, t)


def test_sat01_cannot_lift_local_or_narrow_exclusion(db):
    """Не допускает распространения локального исключения на общий случай.

    @param db Соединение SQLite с реестром.
    """
    t = cubic_case(db)
    q = archive.ensure(db, 1, 8, 3, 2, 1, 0, t["id"])
    h = solver.canonical(8, 1, CUBIC, ())[0]
    ref = archive.remember(db, 8, 3, h, 3)
    r = archive.ensure(db, 1, 8, 3, 2, 1, ref, q["id"])
    local = sat.solve(8, 3, 2, 1, h, target=1, ms=2000)["artifact"]
    assert evidence.verify_artifact(db, r, local)["status"] == "UNSAT"
    with pytest.raises(ValueError, match="Другая область SAT"):
        evidence.verify_artifact(db, q, local)
    narrow = sat.solve(8, 3, 2, 1, cap=1, target=1, ms=2000)["artifact"]
    with pytest.raises(ValueError, match="не все оптимальные"):
        evidence.verify_artifact(db, q, narrow)
    wide = sat.solve(8, 3, 2, 1, cap=3, target=1, ms=2000)["artifact"]
    assert evidence.verify_artifact(db, q, wide)["status"] == "UNSAT"
    with pytest.raises(ValueError, match="Другая область SAT"):
        evidence.verify_artifact(db, r, wide)


def test_st02_formula_types_and_energy(db):
    """Проверяет типы полей формул и энергетическое неравенство.

    @param db Соединение SQLite с реестром.
    """
    h = solver.canonical(25, 1, [(i, (i + 7) % 25) for i in range(25)], ())[0]
    ref = archive.remember(db, 25, 4, h, 3)
    t = archive.ensure(db, 1, 25, 4, 2, 4, ref)
    assert not recheck(db, t)
    for invalid in [True, 1.0, 0]:
        cert = json.loads(t["cert"])
        witness = next(c for c in cert if c["id"] == "energy")
        witness["vector"][0] = invalid
        with transaction(db):
            set_limits(db, t, cert)
        with pytest.raises(ValueError, match="energy"):
            recheck(db, t)


def test_st02_duplicates_and_unknown_version(db):
    """Проверяет отказ при повторе правила или неподдерживаемой версии.

    @param db Соединение SQLite с реестром.
    """
    t = cubic_case(db)
    for cert in ['[{"id":"moore","v":1,"lb":2,"lb":2}]', '[{"id":"moore","v":true,"lb":2}]']:
        with transaction(db):
            db.execute("UPDATE tasks SET cert=? WHERE id=?", (cert, t["id"]))
        with pytest.raises(ValueError):
            recheck(db, t)


def test_st02_transfer_and_invalidating_source(db):
    """Проверяет перенос границы после изменения исходной задачи.

    @param db Соединение SQLite с реестром.
    """
    less = archive.ensure(db, 1, 8, 3)
    more = archive.ensure(db, 1, 8, 4)
    transfer = dict(id="monotone_k", v=1, source=more["id"], lb=2)
    with transaction(db):
        set_limits(db, less, [transfer])
    assert not recheck(db, less)
    audit.audit(db, less["id"])
    # Для одиночной проверки зависимость тоже должна быть перепроверена.
    with transaction(db):
        set_limits(db, more, [dict(id="moore", v=1, lb=3)])
    with pytest.raises(ValueError):
        audit.audit(db, less["id"])
    with transaction(db):
        set_limits(db, more, [dict(transfer, source=less["id"])])
    with pytest.raises(ValueError):
        audit.audit(db, less["id"])
    with transaction(db):
        set_limits(db, less, [dict(transfer, source=123456)])
    with pytest.raises(ValueError):
        audit.audit(db, less["id"])


def test_st02_transfer_local_scope(db):
    """Контролирует совпадение оснований при переносе локального результата.

    @param db Соединение SQLite с реестром.
    """
    refs = [archive.remember(db, 6, 3, h, 2) for h in [((0, 2), (1, 4), (3, 5)), ((0, 3), (1, 4), (2, 5))]]
    t = archive.ensure(db, 1, 6, 3, 2, 1, refs[0])
    for ref in refs:
        source = archive.ensure(db, 1, 6, 3, 2, 2, ref)
        with transaction(db):
            set_limits(db, t, [dict(id="monotone_l", v=1, source=source["id"], lb=2)])
        if ref == refs[0]:
            assert not recheck(db, t)
        else:
            with pytest.raises(ValueError, match="Неверный перенос по L"):
                recheck(db, t)


def test_st02_stale_cap_not_tighter(db):
    """Проверяет область устаревшего ограничения на диаметр колеса.

    @param db Соединение SQLite с реестром.
    """
    t = cubic_case(db)
    q = archive.ensure(db, 1, 8, 3, 2, 1, 0, t["id"])
    # При известном примере P диаметра 3 можно использовать более широкий
    # предел, а для более узкого нужен дополнительный пример.
    for cap in [7, 3, 2]:
        _, cert = rules.bound(8, 3, 2, 1, cap)
        assert any(c.get("cap") == cap for c in cert)
        with transaction(db):
            set_limits(db, q, cert)
        if cap < 3:
            with pytest.raises(ValueError, match="Неподтверждённый предел"):
                recheck(db, q)
        else:
            assert not recheck(db, q)


def test_sat02_reject_bad_deletion_before_end():
    """Выявляет неверно записанное удаление дизъюнкта."""
    payload = rup_payload()
    payload["proof"].insert(0, "d X 0")
    result = sat.replay(artifact_with(payload))
    assert not result["verified"] and not result["stats"]["contradiction"]


def test_sat_boolean_not_cnf_literal():
    """Исключает логические значения из целочисленных номеров литералов."""
    payload = rup_payload()
    assert payload["clauses"][0] == [1]
    payload["clauses"][0] = [True]
    with pytest.raises(ValueError, match="Формула"):
        sat.replay(artifact_with(payload))


def from_planner(db, **config):
    """Получает тестовое задание через обычный планировщик.

    @param db Соединение SQLite с реестром.
    @param config Настройки проверяемой задачи.
    """
    from engine import planner

    cfg = planner.validate_config(config)
    planner.Grid(cfg).fill(db, 1, 0, 10)
    for _ in range(10):
        jobs = planner.select(db, 1, cfg, 1200, 1)
        if not jobs:
            return
        for job in jobs:
            solver.commit(db, 1, job, solver.work(job))
    pytest.fail("Малая контрольная задача не завершилась")


def test_sat01_solver_proof_and_scope(db):
    """Сверяет свидетельство решателя с параметрами фактического запуска.

    @param db Соединение SQLite с реестром.
    """
    from_planner(db, n="10", k="3", stage="wheel", strategy="proof")
    p = archive.one(db, "SELECT * FROM tasks WHERE kind='P'")
    assert p["lb"] == p["ub"] == 3 and p["proved"] and not p["complete"]
    assert recheck(db, p) == 1
    assert audit.audit(db, p["id"])["artifacts"] == 1
    proof = next(c for c in json.loads(p["cert"]) if c["id"] == "sat_rup")
    data = db.execute("SELECT data FROM artifacts").fetchone()[0]
    assert hashlib.sha256(data).hexdigest() == proof["digest"]
    assert sat.replay(data)["params"]["target"] + 1 == proof["lb"] == 3


def test_st02_all_parents(db):
    """Проверяет полноту множества учтённых оснований.

    @param db Соединение SQLite с реестром.
    """
    from_planner(db, n="4", k="3", w="2", l="1", strategy="catalog")
    q = archive.one(db, "SELECT * FROM tasks WHERE kind='Q'")
    assert q["proved"] and q["complete"] and q["classes"] == "17"
    cert = dict(id="all_parents", v=1, parent=q["parent"], count=1, lb=2)
    with transaction(db):
        set_limits(db, q, [cert])
    assert not recheck(db, q)
    audit.audit(db, q["id"])
    for change in (dict(parent=123), dict(count=2), dict(count=False)):
        with transaction(db):
            set_limits(db, q, [cert | change])
        with pytest.raises(ValueError):
            recheck(db, q)
    # Достоверная ссылка потеряет силу при исчезновении R из Q.
    with transaction(db):
        set_limits(db, q, [cert])
        db.execute("UPDATE tasks SET parent=NULL WHERE kind='R'")
    with pytest.raises(ValueError, match="Не проверены все родители"):
        recheck(db, q)


def test_auxiliary_integer_bounds():
    """Проверяет целочисленные ограничения во вспомогательных формулах."""
    n = 2**55 + 2
    assert rules.anchor_min(n, 3, 2) == 2**53 + 1
    assert rules.anchor_min(n - 2, 3, 2) == 2**53
    with pytest.raises(ValueError):
        rules.anchor_min(10, 3, 0)
    assert rules.moore(2, 1) == 1
    assert rules.moore(9, 2) == 4
    assert rules.moore(10, 2) == 5
    with pytest.raises(ValueError):
        rules.moore(4, 1)
    with pytest.raises(ValueError):
        rules.moore(4, 0)


@pytest.mark.parametrize(
    "n,k", [(4, 3), (6, 3), (8, 4), (10, 3), (13, 4), (16, 3), (23, 4), (25, 4), (38, 8)]
)
def test_st02_honest_bounds_preserved(db, n, k):
    """Сверяет корректные границы до и после публикации основания.

    @param db Соединение SQLite с реестром.
    @param n Число вершин в колесе.
    @param k Степень вершины внутри колеса.
    """
    from engine import _native

    p = archive.ensure(db, 1, n, k)
    domains = [
        (w, l) for w in (2, 3, 4) for l in sorted({1, 2, 3, 4, n - 1, n * (w - 1)}) if n * w * l % 2 == 0
    ]
    earlier = [archive.ensure(db, 1, n, k, w, l, 0, p["id"]) for w, l in domains]
    assert audit.audit(db)["tasks"] == len(domains) + 1
    options = dict(start="two_rows") if n == 4 * k + 6 else {}
    row = _native.search(n, k, 1, 0, [], [], 0, 0, 0, 773, b"", options)
    witness = solver.verified(n, k, 1, 0, row["chords"], ())
    archive.publish(db, 1, p, [witness], "проверка границ", 0, {})
    ref = archive.remember(db, n, k, witness[0], witness[2])
    for q in earlier:
        # Старый аргумент с более широким пределом остаётся действительным.
        assert not evidence.validate(db, q, lambda i: archive.task(db, i))
        r = archive.ensure(db, 1, n, k, q["w"], q["l"], ref, q["id"])
        assert not recheck(db, q) and not recheck(db, r)
    assert audit.audit(db)["tasks"] == 2 * len(domains) + 1
