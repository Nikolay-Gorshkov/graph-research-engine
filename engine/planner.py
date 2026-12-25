"""Ленивая сетка параметров, планировщик задач и проверка настроек."""

import datetime as dt
import math
import os
import re
import time
from itertools import product

from . import archive as store
from . import solver
from .verify import check, validate

## Исходные настройки новой вычислительной сессии.
DEFAULTS = dict(
    mode="auto",
    stage="both",
    n="4-16",
    k="3-6",
    w="2-3",
    l="1-3",
    seconds=60,
    until="",
    threads=min(os.cpu_count() or 1, 4),
    cpu=80,
    ram_gb=8,
    storage_gb=1,
    min_free_gb=5,
    strategy="balanced",
    checkpoint=5,
    refresh=1,
    seed=42,
    batch=64,
    slice_ms=100,
    engine="auto",
    fixed="",
    joint=True,
    reuse=True,
    affine=True,
    implicit=True,
    nodes=0,
    steps=0,
)
## Параметры, которые разрешено менять в ходе расчёта.
EDITABLE = ("threads", "cpu", "ram_gb", "storage_gb", "min_free_gb", "strategy", "checkpoint", "refresh")


def numbers(x, lo, hi):
    """Разбирает целые числа и диапазоны в упорядоченный список без повторений.

    @param x Перечень значений и интервалов через запятую.
    @param lo Нижняя граница диапазона включительно.
    @param hi Верхняя граница диапазона включительно.
    """
    vals = set()
    for part in str(x).replace(" ", "").replace("–", "-").split(","):
        match = re.fullmatch(r"(\d+)(?:-(\d+))?", part)
        if not match:
            raise ValueError(f"Некорректный диапазон {x}")
        a, b = map(int, (match[1], match[2] or match[1]))
        if not lo <= a <= b <= hi:
            raise ValueError(f"Допустимые значения от {lo} до {hi}")
        vals.update(range(a, b + 1))
    return sorted(vals)


def fixed_edges(s):
    """Читает список хорд из пар номеров, разделённых запятыми.

    @param s Список хорд вида 0-2,1-4,3-5.
    """
    try:
        return [tuple(map(int, p.strip().split("-"))) for p in s.split(",")]
    except Exception as error:
        raise ValueError("Хорды задаются парами 0-3,1-4,2-5") from error


def validate_config(options, starting=True):
    """Объединяет настройки с исходными значениями и проверяет диапазоны параметров.

    @param options Настройки запуска.
    @param starting Проверять условия начала новой сессии.
    """
    cfg = DEFAULTS | options
    if cfg.keys() - DEFAULTS.keys():
        raise ValueError("Неизвестный параметр запуска")
    for key, choices in dict(
        mode=("auto", "target", "continuous"),
        stage=("both", "wheel", "cylinder"),
        strategy=("balanced", "coverage", "proof", "improve", "catalog", "boundary", "deep"),
        engine=("auto", "exact", "anneal", "tabu", "local", "random"),
    ).items():
        if cfg[key] not in choices:
            raise ValueError(f"Неизвестное значение {key}")
    for key in ("joint", "reuse", "affine", "implicit"):
        if type(cfg[key]) is not bool:
            raise ValueError("Ожидался логический параметр")
    for key, lo, hi in [
        ("threads", 1, os.cpu_count() or 1),
        ("batch", 1, 512),
        ("slice_ms", 1, 2000),
        ("seed", 0, 2**64 - 1),
        ("steps", 0, 10**12),
        ("nodes", 0, 10**12),
    ]:
        if type(cfg[key]) is not int or not lo <= cfg[key] <= hi:
            raise ValueError(f"{key} должен быть целым от {lo} до {hi}")
    for key, lo, hi in [
        ("seconds", 0.01, 315360000),
        ("cpu", 1, 100),
        ("ram_gb", 0.01, 10**6),
        ("storage_gb", 0.0001, 10**6),
        ("min_free_gb", 0, 10**6),
        ("checkpoint", 0.1, 86400),
        ("refresh", 0.1, 86400),
    ]:
        if type(cfg[key]) not in (int, float) or not lo <= cfg[key] <= hi:
            raise ValueError(f"{key} должен лежать в пределах {lo}…{hi}")
    if starting and cfg["until"] and cfg["mode"] != "continuous":
        now = dt.datetime.now()
        end = dt.datetime.combine(now.date(), dt.datetime.strptime(cfg["until"], "%H:%M").time())
        if end <= now:
            end += dt.timedelta(days=1)
        cfg["seconds"] = (end - now).total_seconds()
    grid = Grid(cfg)
    if not any(grid.legal(x) for x in grid.probes()):
        raise ValueError("В заданных диапазонах нет допустимых задач. Проверьте степени и чётность квот.")
    if cfg["fixed"]:
        if cfg["stage"] != "cylinder" or len(grid.ns) * len(grid.ks) != 1:
            raise ValueError("Для фиксированных хорд выберите цилиндр и единственные N,K")
        check(grid.ns[0], grid.ks[0], 1, 0, fixed_edges(cfg["fixed"]))
    if grid.ns[-1] * grid.ws[-1] > 4096:
        raise ValueError("Данная сборка поддерживает до 4096 вершин")
    if cfg["engine"] == "exact" and grid.ns[-1] * grid.ws[-1] > 64:
        raise ValueError("Для точного метода требуется NW≤64")
    return cfg


def specification(cfg):
    """Определяет порядок координат сетки для проверки сохранённого положения.

    @param cfg Проверенные параметры сессии.
    """
    grid = Grid(cfg)
    chords = ()
    if cfg["fixed"]:
        chords = solver.canonical(grid.ns[0], 1, fixed_edges(cfg["fixed"]), ())[0]
    return (cfg["stage"], grid.ns, grid.ks, grid.ws, grid.ls, chords)


def _member(t):
    """Вычисляет числовой ключ задачи для сверки состава сессии.

    @param t Строка задачи из реестра.
    """
    return int(store.journal.digest([t[x] for x in ("id", "kind", "n", "k", "w", "l", "ref")]), 16)


def register_grid(db, sid, cfg):
    """Регистрирует описание сетки перед выдачей первой задачи.

    @param db Соединение SQLite с реестром.
    @param sid Номер вычислительной сессии.
    @param cfg Проверенные параметры сессии.
    """
    db.execute(
        "INSERT INTO grid_progress VALUES(?,?,0,0,'0')", (sid, store.journal.digest(specification(cfg)))
    )


def check_grid(db, sid, cfg, cursor):
    """Проверяет сетку, число зарегистрированных точек и положение обхода.

    @param db Соединение SQLite с реестром.
    @param sid Номер вычислительной сессии.
    @param cfg Проверенные параметры сессии.
    @param cursor Номер следующей точки в сетке параметров.
    """
    progress = store.one(db, "SELECT * FROM grid_progress WHERE session=?", sid)
    if (
        not progress
        or progress["spec"] != store.journal.digest(specification(cfg))
        or progress["cursor"] != cursor
    ):
        raise ValueError("Курсор не принадлежит сохранённой сетке")
    root = count = 0
    for row in db.execute("SELECT t.* FROM scope s JOIN tasks t ON s.task=t.id WHERE session=?", (sid,)):
        root ^= _member(row)
        count += 1
    if progress["root"] != str(root) or count != progress["registered"]:
        raise ValueError("Нарушена целостность состава сессии")


class Grid:
    """Прямоугольная сетка параметров с последовательной регистрацией допустимых точек."""

    def __init__(self, cfg):
        """Разбирает оси сетки и вычисляет размер их декартова произведения.

        @param cfg Проверенные параметры сессии.
        """
        ## Проверенные настройки расчёта.
        self.cfg = cfg
        ## Числа вершин в одном колесе.
        self.ns = numbers(cfg["n"], 4, 512)
        ## Внутренние степени.
        self.ks = numbers(cfg["k"], 3, 511)
        ## Числа слоёв по второму этапу.
        self.ws = [1] if cfg["stage"] == "wheel" else numbers(cfg["w"], 2, 12)
        ## Числа соседей в других слоях.
        self.ls = [0] if cfg["stage"] == "wheel" else numbers(cfg["l"], 1, 4095)
        ## Число точек до проверки допустимости.
        self.size = math.prod(map(len, (self.ns, self.ks, self.ws, self.ls)))
        ## Хорды основания при расчёте фиксированной ветви.
        self.fixed = None

    def legal(self, x):
        """Проверяет допустимость одной четвёрки параметров.

        @param x Четвёрка N, K, W, L.
        """
        try:
            validate(*x)
            return True
        except ValueError:
            return False

    def probes(self):
        """Выбирает значения обеих чётностей для проверки существования допустимой точки."""

        # Для существования достаточно самого малого K,L каждой чётности.
        def first(xs):
            """Берёт минимальное значение каждой представленной чётности."""
            return list(dict((x % 2, x) for x in reversed(xs)).values())

        return product(self.ns, first(self.ks), self.ws, first(self.ls))

    def point(self, i):
        """Преобразует сквозной номер точки в четвёрку параметров.

        @param i Номер точки с нуля до размера сетки без правого конца.
        """
        i, l = divmod(i, len(self.ls))
        i, w = divmod(i, len(self.ws))
        n, k = divmod(i, len(self.ks))
        return self.ns[n], self.ks[k], self.ws[w], self.ls[l]

    def fill(self, db, sid, cursor, budget):
        """Добавляет очередные допустимые задачи с учётом бюджета регистрации.

        @param db Соединение SQLite с реестром.
        @param sid Номер вычислительной сессии.
        @param cursor Номер следующей точки в сетке параметров.
        @param budget Бюджет просмотра точек.
        @return Положение для продолжения обхода сетки.
        """
        deadline = time.monotonic() + 0.04
        issued = 0
        progress = store.one(db, "SELECT * FROM grid_progress WHERE session=?", sid)
        if progress:
            if progress["cursor"] != cursor:
                raise ValueError("Устаревший курсор сетки")
            root, count = int(progress["root"]), progress["registered"]
        while cursor < self.size and issued < budget and time.monotonic() < deadline:
            x = self.point(cursor)
            cursor += 1
            if not self.legal(x):
                # Сразу пропускаем целую строку недопустимой степени.
                if x[1] >= x[0] or x[0] * x[1] % 2:
                    width = len(self.ls) * len(self.ws)
                    cursor = ((cursor - 1) // width + 1) * width
                continue
            n, k, w, l = x
            if self.cfg["fixed"]:
                if self.fixed is None:
                    h = solver.canonical(n, 1, fixed_edges(self.cfg["fixed"]), ())[0]
                    self.fixed = store.remember(db, n, k, h, check(n, k, 1, 0, h)["diameter"])
                group = [store.ensure(db, sid, n, k, w, l, self.fixed)]
            else:
                p = store.ensure(db, sid, n, k)
                group = [p]
                if w > 1:
                    group.append(store.ensure(db, sid, n, k, w, l, 0, p["id"]))
            for t in group:
                added = db.execute("INSERT OR IGNORE INTO scope VALUES(?,?)", (sid, t["id"])).rowcount
                if progress and added:
                    root ^= _member(t)
                    count += 1
            issued += 1
        if progress:
            db.execute(
                "UPDATE grid_progress SET cursor=?,root=?,registered=? WHERE session=?",
                (cursor, str(root), count, sid),
            )
        db.execute("UPDATE sessions SET cursor=? WHERE id=?", (cursor, sid))
        return cursor


def priority(t, cfg, now):
    """Вычисляет приоритет задачи по её границам, возрасту и выбранной стратегии.

    @param t Строка задачи из реестра.
    @param cfg Проверенные параметры сессии.
    @param now Текущая отметка времени.
    """
    size = t["n"] * t["w"]
    wait = min(300, now - t["touched"]) if t["touched"] else 1
    gap = (t["ub"] or t["lb"]) - t["lb"]
    s = cfg["strategy"]
    p = 20 * (t["ub"] is None) + 2 * (t["kind"] == "P") + min(4, t["children"] * 0.2)
    if s in ("proof", "balanced") and t["ub"] is None:
        # При d(H)≤2 нулевой сдвиг уже даёт D2≤3. Отдельно
        # поднимаем общие задачи с подтверждёнными родителями.
        if t["kind"] == "Q":
            p += 1.8 * t.get("ready", 0)
            if t["w"] == 2 and t.get("cap") == 2 and t["lb"] >= 3:
                p += 2
        if 2 * (t["k"] + t["l"]) >= size - 1:
            p += 2
    if s == "coverage":
        p += 30 * (t["attempts"] == 0)
    if s == "proof":
        p += 10 / (1 + gap) + 5 * (size <= 16)
    if s == "improve":
        p += 2 * gap + 3 * (t["changed"] > now - 10)
    if s == "catalog":
        p += 5 * t["proved"] + 4 * (size <= 16)
    if s == "boundary":
        p += 8 * (gap == 1) + min(5, abs(t["n"] - t["k"] ** 2) ** -0.5 if t["n"] != t["k"] ** 2 else 5)
    if s == "deep":
        p += math.log1p(size)
    return p + wait - 0.1 * math.log1p(t["attempts"]) - 0.2 * math.log(size)


def select(db, sid, cfg, ms, slots, rescue=False):
    """Подбирает задания на ближайший пакет с учётом зависимостей и числа потоков.

    @param db Соединение SQLite с реестром.
    @param sid Номер вычислительной сессии.
    @param cfg Проверенные параметры сессии.
    @param ms Бюджет времени в миллисекундах.
    @param slots Число свободных мест в пакете.
    @param rescue Режим дополнительного отбора при нехватке заданий.
    """
    store.journal.guard(db)
    field = "complete" if cfg["strategy"] == "catalog" else "proved"
    order = "(t.touched=0), t.touched,t.id" if rescue else "t.touched,t.id"
    rows = [
        dict(row)
        for row in db.execute(
            f"""SELECT t.id,t.n,t.k,t.w,t.l,t.kind,t.touched,t.ub,t.lb,t.changed,t.attempts,t.proved,
       p.ub cap,p.proved ready,CASE WHEN t.kind='P' THEN (SELECT count(*) FROM tasks s WHERE s.parent=t.id) ELSE 0 END children
       FROM scope a JOIN tasks t ON a.task=t.id LEFT JOIN tasks p ON p.id=t.parent
       WHERE a.session=? AND NOT t.{field} AND (t.kind!='Q' OR p.ub IS NOT NULL)
       ORDER BY {order} LIMIT 128""",
            (sid,),
        )
    ]
    if not rows and field == "complete":
        # Глобальный каталог может быть полным раньше каталогов проигравших H.
        rows = [
            dict(row)
            for row in db.execute(
                """SELECT r.*,0 children FROM scope a
            JOIN tasks q ON q.id=a.task JOIN tasks r ON r.parent=q.id JOIN tasks p ON p.id=q.parent
            JOIN wheels h ON h.id=r.ref AND h.d=p.ub
            WHERE a.session=? AND q.kind='Q' AND q.complete AND NOT r.complete
            ORDER BY r.touched,r.id LIMIT 128""",
                (sid,),
            )
        ]
    now = time.time()
    jobs = []
    active = set()
    for t in sorted(rows, key=lambda t: (0 if rescue and t["touched"] else 1, -priority(t, cfg, now))):
        if len(jobs) >= slots:
            break
        if t["id"] in active:
            continue
        if "stage" not in t:
            t = store.task(db, t["id"])
        job = solver.prepare(db, sid, t, cfg, ms)
        if not job and t["kind"] == "Q":
            # Для неполного множества H продолжаем I, даже если его минимум уже доказан.
            p = store.task(db, t["parent"])
            if not p["complete"] and p["id"] not in active:
                job = solver.prepare(db, sid, p, dict(cfg, strategy="catalog"), ms)
        if job and job["t"]["id"] not in active:
            jobs.append(job)
            active.add(job["t"]["id"])
    return jobs
