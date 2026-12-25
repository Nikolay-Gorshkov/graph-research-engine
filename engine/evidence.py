"""Проверка оснований нижней границы, включая каждое применение сертификата.

Здесь visit(id) проверяет зависимую задачу целиком и возвращает её строку.
Верхние оценки, покрытие и защита от циклических зависимостей проверяются
вызывающей процедурой audit. У R нет зависимости от оптимальности её колеса.
"""

import hashlib
import json

from . import archive, rules, sat

## Способы обоснования полноты каталога.
COVERAGE = {"exhaustion", "implicit", "singleton", "isomorphism"}


def _require(ok, reason):
    """Отклоняет необоснованный переход к новой нижней границе.

    @param ok Проверяемое условие.
    @param reason Причина отклонения.
    """
    if not ok:
        raise ValueError(reason)


def _positive_id(value):
    """Проверяет, что идентификатор является положительным целым числом.

    @param value Проверяемая ссылка на задачу или свидетельство.
    """
    _require(type(value) is int and value > 0, "Некорректная ссылка в доказательстве")
    return value


def _parent_ceiling(t, p):
    """Проверяет применимость ограничения на диаметр основания.

    @param t Строка задачи из реестра.
    @param p Запись родительской задачи P.
    """
    _require(
        p["kind"] == "P" and (t["n"], t["k"]) == (p["n"], p["k"]),
        "Другая родительская область P",
    )
    # Без опубликованного примера выделенный цикл гарантирует достижимость
    # на радиусе N−1. Меньший предел требует отдельного обоснования.
    return p["ub"] if p["ub"] is not None else p["n"] - 1


def verify_artifact(db, t, data):
    """Заново строит формулу и сверяет область доказательства с текущей задачей.

    @param db Соединение SQLite с реестром.
    @param t Строка задачи из реестра.
    @param data Байты подтверждения от порогового решателя.
    """
    proof = sat.replay(data)
    par = proof["params"]
    _require(proof["verified"], "Проверка артефакта SAT не пройдена")
    _require(
        proof["stats"]["kind"] == t["kind"] and all(par[x] == t[x] for x in "nkwl"),
        "Другая область SAT",
    )
    if t["kind"] == "R":
        _require(tuple(par["h"]) == archive.wheel(db, t["ref"])[0], "Другое колесо в пороге R")
    if t["kind"] == "Q" and proof["status"] == "UNSAT":
        p = archive.task(db, t["parent"])
        _require(par["cap"] >= _parent_ceiling(t, p), "Запрет SAT охватывает не все оптимальные колёса")
    return proof


def _artifacts(db, t):
    """Читает и проверяет сохранённые свидетельства для задачи.

    @param db Соединение SQLite с реестром.
    @param t Строка задачи из реестра.
    """
    proofs = {}
    for a in db.execute("SELECT kind,digest,data FROM artifacts WHERE task=?", (t["id"],)):
        _require(a["kind"] == "sat", "Неизвестный вид артефакта")
        _require(
            isinstance(a["data"], bytes) and hashlib.sha256(a["data"]).digest() == a["digest"],
            "Повреждён артефакт SAT",
        )
        key = a["digest"].hex()
        _require(key not in proofs, "Неоднозначная ссылка на артефакт SAT")
        proof = verify_artifact(db, t, a["data"])
        proofs[key] = (proof["status"], proof["params"]["target"])
    return proofs


def _sat_link(proofs, c):
    """Сверяет ссылку на доказательство неразрешимости с исключённым порогом.

    @param proofs Проверенные результаты решателя.
    @param c Проверяемый шаг обоснования.
    """
    _require(
        set(c) == {"id", "v", "lb", "digest"} and isinstance(c["digest"], str),
        "Неверная ссылка SAT",
    )
    _require(c["digest"] in proofs, "Потерян артефакт SAT")
    status, target = proofs[c["digest"]]
    _require(status == "UNSAT" and c["lb"] == target + 1, "Неверный порог SAT")


def _monotone(visit, t, c):
    """Проверяет допустимость переноса оценки между задачами с разными степенями.

    @param visit Функция проверки зависимой задачи по её номеру.
    @param t Строка задачи из реестра.
    @param c Проверяемый шаг обоснования.
    """
    _require(set(c) == {"id", "v", "lb", "source"}, "Неверные поля переноса границы")
    source = visit(_positive_id(c["source"]))
    _require(
        source["kind"] == t["kind"] and source["n"] == t["n"] and source["lb"] >= c["lb"],
        "Оценка не следует из подтверждённого источника",
    )
    if c["id"] == "monotone_k":
        _require(t["kind"] == "P" and source["k"] > t["k"], "Неверный перенос по K")
    else:
        _require(
            t["kind"] in ("R", "Q")
            and source["w"] == t["w"] == 2
            and source["k"] == t["k"]
            and source["l"] > t["l"]
            and source["ref"] == t["ref"]
            and (t["kind"] == "R" or source["parent"] == t["parent"]),
            "Неверный перенос по L",
        )


def _all_parents(db, visit, t, p, c):
    """Проверяет охват оснований при выводе общей границы из локальных результатов.

    @param db Соединение SQLite с реестром.
    @param visit Функция проверки зависимой задачи по её номеру.
    @param t Строка задачи из реестра.
    @param p Запись родительской задачи P.
    @param c Проверяемый шаг обоснования.
    """
    _require(
        p is not None
        and p["complete"]
        and p["proved"]
        and set(c) == {"id", "v", "lb", "parent", "count"}
        and _positive_id(c["parent"]) == p["id"]
        and type(c["count"]) is int,
        "Для общей оценки по R нужен полный каталог P",
    )
    ids = {x[0] for x in db.execute("SELECT wheel FROM graphs WHERE task=? AND d=?", (p["id"], p["ub"]))}
    _require(ids and len(ids) == c["count"] == p["graphs"], "Не совпало множество родителей P")
    rows = db.execute(
        """SELECT r.id FROM tasks r JOIN wheels h ON h.id=r.ref
           WHERE r.parent=? AND h.d=?""",
        (t["id"], p["ub"]),
    )
    for row in rows:
        r = visit(row["id"])
        _require(
            r["kind"] == "R"
            and all(r[x] == t[x] for x in "nkwl")
            and r["ref"] in ids
            and r["lb"] >= c["lb"],
            "Оценка Q не следует из R",
        )
        ids.remove(r["ref"])
    _require(not ids, "Не проверены все родители для оценки Q")


def _formula(t, c, h, cap, formulas):
    """Сверяет сохранённый шаг с результатом повторного вычисления правила.

    @param t Строка задачи из реестра.
    @param c Проверяемый шаг обоснования.
    @param h Хорды фиксированного колеса в локальной нумерации.
    @param cap Верхнее ограничение на диаметр основания.
    @param formulas Правила, к которым относится данная граница.
    """
    # Ранее проверенная более широкая область остаётся пригодной после
    # уменьшения UB у P. Сохраняем исходную область аргументов формулы.
    recorded = c.get("cap", cap)
    if "cap" in c:
        _require(
            type(recorded) is int and cap is not None and recorded >= cap,
            "Неподтверждённый предел диаметра в формуле",
        )
    if recorded not in formulas:
        _, derived = rules.bound(t["n"], t["k"], t["w"], t["l"], recorded, h)
        formulas[recorded] = derived

    # Не допускаем совпадения True с 1 и 2.0 с 2 в целочисленном выводе.
    def key(item):
        """Формирует ключ для сопоставления экземпляров одного правила."""
        return json.dumps(item, sort_keys=True, ensure_ascii=False, allow_nan=False)

    _require(
        any(key(c) == key(item) for item in formulas[recorded]),
        f"Не воспроизведено основание границы {c['id']}",
    )


def validate(db, t, visit):
    """Проверяет происхождение каждой заявленной нижней границы.

    Границу для Q можно перенести с R, только если учтены все оптимальные основания.

    @param db Соединение SQLite с реестром.
    @param t Строка задачи из реестра.
    @param visit Функция проверки зависимой задачи по её номеру.
    @return Число проверенных артефактов.
    """
    _require(isinstance(t["cert"], str), "Отсутствует запись доказательств")
    cert = json.loads(t["cert"], object_pairs_hook=sat.unique_fields)
    _require(isinstance(cert, list), "Нужен список оснований границы")
    p = h = cap = None
    if t["kind"] == "Q":
        p = visit(_positive_id(t["parent"]))
        cap = _parent_ceiling(t, p)
    elif t["kind"] == "R":
        h, cap = archive.wheel(db, t["ref"])
    proofs = _artifacts(db, t)
    formulas = {}
    lb = 1  # В каждой допустимой задаче есть хотя бы две разные вершины.
    for c in cert:
        _require(
            isinstance(c, dict)
            and isinstance(c.get("id"), str)
            and type(c.get("v")) is int
            and c["v"] == 1
            and type(c.get("lb")) is int
            and c["lb"] >= 1,
            "Неизвестная версия или неверные поля доказательства",
        )
        name = c["id"]
        if name == "sat_rup":
            _sat_link(proofs, c)
        elif name in COVERAGE:
            _require(
                t["kind"] in ("P", "R") and c["lb"] == t["ub"] and _positive_id(c.get("task")) == t["id"],
                "Неверная ссылка на покрытие",
            )
        elif name in ("monotone_k", "monotone_l"):
            _monotone(visit, t, c)
        elif name == "all_parents":
            _all_parents(db, visit, t, p, c)
        else:
            _require(name in rules.RULES, f"Неизвестное правило {name}")
            _formula(t, c, h, cap, formulas)
        lb = max(lb, c["lb"])
    _require(type(t["lb"]) is int and lb == t["lb"], "Граница не согласована с доказательством")
    return len(proofs)
