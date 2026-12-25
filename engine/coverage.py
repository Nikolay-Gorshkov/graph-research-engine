"""Основания окончания обхода. Уровень доверия к ядру и независимый пересчёт различны."""

from . import archive as store
from . import journal
from .codec import pairs, ring


def _check(ok, message):
    if not ok:
        raise ValueError(message)


def optimal(db, t):
    for obj in db.execute("SELECT * FROM graphs WHERE task=? AND d=?", (t["id"], t["ub"])):
        x = store.decode(db, obj)
        yield x["chords"] if t["w"] == 1 else x["external"]


def _manual(db, t):
    """Проверка старого внутреннего API done без журнала. Те же доверенные правила DFS."""
    from . import _native

    n, k, w, l = (t[x] for x in "nkwl")
    _check(n * w <= 64 and t["graphs"] <= 100000, "Нужен журнал точного перебора")
    h = store.wheel(db, t["ref"])[0] if t["ref"] else ()
    have = set(optimal(db, t))
    state = b""
    for _ in range(250):
        out = _native.exact(n, k, w, l, h, t["ub"], 50, 512, state, {"all": True})
        for d, e in out["solutions"]:
            _check(d == t["ub"] and tuple(e) in have, "Перебор нашёл пропущенный класс или лучший диаметр")
            have.remove(tuple(e))
        if out["done"]:
            _check(not have, "Лишние классы вне результата перебора")
            return
        state = out["state"]
    raise ValueError("Исчерпан бюджет подтверждения. Требуется штатный перебор с журналом")


def _transport(db, t, c, visit):
    from .solver import canonical

    n = t["n"]
    _check(type(c["source"]) is int and t["kind"] == "R", "Недопустимый источник переноса")
    origin = visit(c["source"])
    _check(
        origin["kind"] == "R"
        and all(origin[x] == t[x] for x in "nkwl")
        and origin["complete"]
        and not origin["implicit"]
        and origin["ub"] == t["ub"]
        and origin["classes"] == t["classes"]
        and origin["id"] != t["id"],
        "Источник переноса неполон",
    )
    phi = c["mapping"]
    _check(all(type(i) is int for i in phi) and sorted(phi) == list(range(n)), "Подмена биекции")
    a, b = (store.wheel(db, x["ref"])[0] for x in (origin, t))
    _check(pairs((phi[i], phi[j]) for i, j in ring(n) + a) == pairs(ring(n) + b), "Колёса не изоморфны")

    def at(i):
        return i // n * n + phi[i % n]

    expected = {canonical(n, t["w"], b, [(at(i), at(j)) for i, j in e])[1] for e in optimal(db, origin)}
    _check(expected == set(optimal(db, t)), "Перенесены не все классы источника")


def validate(db, t, c, visit, *, replay=False):
    n, k, w, l = (t[x] for x in "nkwl")
    name = c["id"]
    fields = {"task", "lb", "v", "nodes", "id"}
    _check(
        t["complete"] and t["graphs"] and t["ub"] == c["lb"] and t["implicit"] == (name == "implicit"),
        "Нет свидетеля или неверный тип покрытия",
    )
    _check(type(c.get("nodes")) is int and c["nodes"] >= 0, "Некорректный счётчик перебора")
    if name == "singleton":
        _check(
            t["graphs"] == 1 and (k == n - 1 if w == 1 else l == n * (w - 1)), "Единственность не доказана"
        )
    elif name == "implicit":
        cap = store.wheel(db, t["ref"])[1]
        _check(
            w == 2
            and (l == n - 1 or (l == 1 and (k == n - 1 or (cap == 2 and n > 2 * k + 1))))
            and t["ub"] == (3 if l == 1 and k < n - 1 else 2),
            "Необоснованная формула каталога",
        )
    elif name == "isomorphism":
        fields.update(("mapping", "source"))
        _transport(db, t, c, visit)
    elif name == "exhaustion":
        fields.update(("parts", "target", "partition_sha256"))
        rows = journal.check_progress(db, t)
        _check(
            c["target"] == t["ub"]
            and c["parts"] == [x[0] for x in rows]
            and journal.digest(rows) == c["partition_sha256"],
            "Подмена состава ветвей или порога",
        )
        if rows:
            _check(
                all(r[5] for r in rows) and sum(r[4] for r in rows) == c["nodes"],
                "Необоснованное завершение перебора",
            )
        if not rows or replay:
            _manual(db, t)
    else:
        raise ValueError("Неизвестный тип покрытия")
    _check(set(c) == fields, "Неверные поля подтверждения покрытия")
