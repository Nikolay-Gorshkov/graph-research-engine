"""Подготовка пакетов вне рабочих потоков и публикация результатов одним писателем."""

import hashlib
import time
from functools import lru_cache

from . import _native as core
from . import archive as dbs
from . import (
    bipartite,
    color_obstruction,
    cover_pairs,
    dihedral,
    even_lift,
    flip_pairs,
    group_lift,
    journal,
    layer_blocks,
    layer_coloring,
    layer_design,
    layer_lift,
    layer_odd,
    layer_pairs,
    multilift,
    multipartite,
    prism,
    prism_blocks,
    prism_shifts,
    regroup,
    sparse_layers,
    support_bound,
    three_dense,
    three_layers,
    three_odd,
    tight_layers,
    unequal_groups,
    voltage,
)
from .archive import checkpoint, graph, one, task, wheel
from .codec import all_edges, pairs, ring, virtual_at
from .verify import check, rebuild


def canonical(n, w, h, e):
    """Приводит колесо к канонической нумерации и согласованно переставляет внешние рёбра.

    При смене нумерации основания одно преобразование одновременно действует во всех слоях.

    @param n Число вершин в колесе.
    @param w Число одинаковых слоёв.
    @param h Хорды фиксированного колеса в локальной нумерации.
    @param e Рёбра между слоями в сквозной нумерации.
    """
    raw = pairs(h)
    h = tuple(core.canon(n, 1, raw))
    if w == 1:
        return h, ()
    return h, tuple(core.canon(n, w, _translate(n, raw, h, e)))


def _translate(n, raw, h, e):
    """Переносит рёбра без перебора перестановок слоёв до верификации."""
    if raw != h:
        pi = dihedral.mapping(n, raw, h)

        def apply(a):
            """Меняет локальный номер вершины, сохраняя номер её слоя."""
            return a // n * n + pi[a % n]

        e = [(apply(a), apply(b)) for a, b in e]
    return e


def verified(n, k, w, l, h, e, d=None):
    """Приводит граф к каноническому виду и заново вычисляет расстояния.

    @param n Число вершин в колесе.
    @param k Степень вершины внутри колеса.
    @param w Число одинаковых слоёв.
    @param l Внешняя степень вершины в цилиндре.
    @param h Хорды фиксированного колеса в локальной нумерации.
    @param e Рёбра между слоями в сквозной нумерации.
    @param d Диаметр графа.
    @return Хорды, межслойные рёбра, диаметр и рассчитанные показатели.
    """
    h, e = canonical(n, w, h, e)
    m = check(n, k, w, l, h, e, d)
    return h, e, m["diameter"], m


@journal.atomic
def _construction_parent(db, sid, p, q, special):
    """Регистрирует оптимальное основание конструкции, в том числе в старом реестре.

    @param db Соединение с реестром.
    @param sid Номер сессии.
    @param p Задача основания с известным оптимумом.
    @param q Сводная задача, в которой конструкция достигает нижней границы.
    @param special Пара из хорд и переходов или None для случая одного цикла дополнения.
    @return Задача R для канонического стартового колеса.
    """
    n, k, w = q["n"], q["k"], q["w"]
    if special is None:
        h = core.search(n, k, 1, 0, (), (), 0, 2, 0, 0, b"", {})["chords"]
    else:
        h = special[0]
    from . import rules

    witness = verified(n, k, 1, 0, h, (), rules.bound(n, k)[0])
    ref = dbs._remember_verified(db, n, k, witness[0], witness[2])
    if not one(db, "SELECT 1 FROM graphs WHERE task=? AND wheel=?", p["id"], ref):
        dbs.publish(db, sid, p, [witness], "Конструкция", 0, {})
    return dbs.ensure(db, sid, n, k, w, q["l"], ref, q["id"])


def _pair_family(n, k, w, l):
    """Область построения на инволюциях, включая точную тройку диаметра три."""
    return (
        w >= 3
        and l >= w - 1
        and k < n - 1
        and (n <= 2 * k + 1 or (n == 2 * k + 2 and (k % 4 in (0, 3) or (w, l) == (3, 2))))
    )


def _three_choice(n, k):
    """Заготовка из трёх слоёв в общей нумерации основания."""
    if n <= 2 * k:
        return three_dense.candidate(n, k), 2
    if n == 2 * k + 1:
        return three_odd.candidate(n, k), 2
    return three_layers.candidate(n, k), 2 if k % 4 in (0, 3) else 3


def _lift_family(n, k, w, l):
    """Выбирает построение без создания списка внешних рёбер."""
    if w < 2 or l == n * (w - 1) or n <= 2 * k + 1:
        return None
    if prism_shifts.applies(n, k, w, l):
        return "prism_shifts"
    if n == 2 * k + 2 and k % 4 in (1, 2) and w >= 3 and l >= max(3, w - 1):
        return "multilift"
    if _pair_family(n, k, w, l):
        # У этого семейства _selected возвращает три исходных согласованных
        # паросочетания. Их достраивают один раз при фиксации основания.
        return None
    if w >= 5 and w % 2 and l == w - 1 and n == 2 * k + w - 1:
        return "tight_layers"
    if multilift.applies(n, k, w, l):
        return "expanded"
    if regroup.applies(n, k, w, l):
        return "regroup"
    if prism_blocks.parts(n, k, w, l):
        return "prism_blocks"
    if even_lift.applies(n, k, w, l):
        return "even_lift"
    return None


def _lift(kind, n, k, w, l):
    """Строит одно решение в критической полосе или за её пределами."""
    if kind == "prism_shifts":
        return prism_shifts.candidate(n, k, l)
    if kind == "multilift":
        return multilift.candidate(n, k, w, l)
    if kind == "expanded":
        return multilift.expanded(n, k, w, l)
    if kind == "regroup":
        return regroup.candidate(n, k, w, l)
    if kind == "prism_blocks":
        return prism_blocks.candidate(n, k, w, l)
    if kind == "even_lift":
        return even_lift.expanded(n, k, w, l)
    return tight_layers.candidate(n, k, w)


def _selected(n, k, w, l=1):
    """Задаёт основание совместной конструкции и ожидаемый диаметр цилиндра."""
    if kind := _lift_family(n, k, w, l):
        return _lift(kind, n, k, w, l), 2
    if prism.applies(n, k, w, l):
        return prism.candidate(n, k, l), 2
    if voltage.applies(n, k, w, l):
        return voltage.example(n), 3
    if _pair_family(n, k, w, l):
        return _three_choice(n, k)
    if 2 <= l < w - 1:
        return sparse_layers.candidate(n, k, w, l), 3
    if l != 1:
        return None, 3
    if four := unequal_groups.four_candidate(n, k, w):
        return four, 4
    if w > n and k < n - 2 and (four := support_bound.four_candidate(n, k, w)):
        return four, 4
    special = layer_blocks.candidate(n, k, w) or unequal_groups.candidate(n, k, w)
    if not special and n >= 4 * (w - 1) - 2:
        return layer_coloring.candidate(n, k, w), 4
    return special, 3


def construct(n, k, w, l, *, include_edges=False, fixed_bipartite=False, free_base=False):
    """Строит один свидетель без реестра, отжига и вывода о полноте каталога."""
    from . import rules
    from .extend_pairs import expand as extend_layers
    from .verify import validate

    validate(n, k, w, l)
    if w < 2 or n * w > 4096:
        raise ValueError("Для построения цилиндра нужны W≥2 и NW≤4096")
    record = dict(n=n, k=k, w=w, l=l)
    if free_base:
        if fixed_bipartite:
            raise ValueError("Нельзя одновременно фиксировать и свободно выбирать основание")
        # Этот вариант не участвует в публикации Q. В границе разрешаем
        # произвольное основание, даже если наш пример оптимален сам по себе.
        record["scope"] = "free"
    if fixed_bipartite:
        if n != 2 * k:
            raise ValueError("Для K_{m,m} требуется N=2K")
        record.update(scope="R", base="complete_bipartite")
        h = tuple((i, j) for i in range(n) for j in range(i + 3, n, 2) if j - i < n - 1)
        if l >= w - 1:
            e = bipartite.construct(k, w, l)
            if e is None:
                # На критической степени гарантируем верхнюю оценку три.
                assert l == w - 1
                e = tuple(
                    (i * n + x, j * n + x) for i in range(w) for j in range(i + 1, w) for x in range(n)
                )
        elif l == 1:
            e = _block_edges(n, k, w, h)
        else:
            e = sparse_layers.construct(n, k, w, l, h)
        if e is None:
            return dict(record, status="unknown", proved=False)
        example = h, e
    elif (
        free_base
        and l == 1
        and (alternative := unequal_groups.nonoptimal_candidate(n, k, w) or group_lift.candidate(n, k, w))
    ):
        example = alternative
    elif w == 2 and n <= 2 * k + 1 and k < n - 1:
        example = prism.candidate(n, k, l)
    else:
        example, _ = _selected(n, k, w, l)
    if example is not None:
        h, e = example
        if not fixed_bipartite and _pair_family(n, k, w, l) and (w, l) != (3, 2):
            e = extend_layers(n, w, l, e)
    elif l >= w - 1:
        # Даже при запрете диаметра два достаточно произвольных биекций
        # между слоями для достижения трёх на оптимальном основании.
        h = core.search(n, k, 1, 0, (), (), 0, 2, 0, 0, b"", {})["chords"]
        if w == 2:
            e = tuple((i, n + (i + s) % n) for i in range(n) for s in range(l))
        else:
            perm = range(n) if n % 2 else [i ^ 1 for i in range(n)]
            e = extend_layers(n, w, l, flip_pairs.edges(n, perm))
    else:
        return dict(record, status="unknown", proved=False)
    cap = check(n, k, 1, 0, h)["diameter"]
    d = check(n, k, w, l, h, e)["diameter"]
    lb, cert = rules.bound(n, k, w, l, None if free_base else cap, h if fixed_bipartite else None)
    parent = rules.bound(n, k)[0]
    if lb > d or parent > cap:
        raise ValueError("Противоречие между границей и проверенным примером")
    record.update(
        status="verified",
        base_diameter=cap,
        base_proved=parent == cap,
        diameter=d,
        lower_bound=lb,
        proved=lb == d and (free_base or parent == cap),
        certificate=cert,
    )
    if include_edges:
        record.update(chords=h, external=e)
    return record


def parent_task(db, sid, q, catalog):
    """Выбирает или регистрирует ветвь R для одного из лучших оснований задачи Q.

    @param db Соединение SQLite с реестром.
    @param sid Номер вычислительной сессии.
    @param q Запись общей задачи Q.
    @param catalog Требуется ли полный каталог вместо одного доказательства минимума.
    """
    p = task(db, q["parent"])
    if not p["ub"]:
        return None
    special, goal = None, 3
    # При открытом пороге два пример диаметра три на другом основании
    # не оправдывает замену текущего H и перезапуск поиска.
    sparse_open = 2 <= q["l"] < q["w"] - 1 and q["lb"] <= 2 and q["k"] < q["n"] - 1
    if not q["proved"] and not sparse_open:
        special, goal = _selected(q["n"], q["k"], q["w"], q["l"])
    if special or (
        not q["proved"]
        and layer_design.applies(q["n"], q["k"], q["w"], q["l"])
        and layer_design.design((q["n"],))
    ):
        # У другого оптимального основания минимум R может быть строго больше Q.
        r = _construction_parent(db, sid, p, q, special)
        if not r["ub"] or r["ub"] > goal:
            return r
        dbs.refresh(db, sid, q)
        if not catalog and q["proved"]:
            return None
    h = one(
        db,
        """SELECT g.wheel FROM graphs g WHERE g.task=? AND g.d=? AND NOT EXISTS
        (SELECT 1 FROM tasks r WHERE r.n=? AND r.k=? AND r.w=? AND r.l=? AND r.ref=g.wheel AND r.parent IS NOT NULL AND r.ub IS NOT NULL)
        ORDER BY g.id LIMIT 1""",
        p["id"],
        p["ub"],
        q["n"],
        q["k"],
        q["w"],
        q["l"],
    )
    if h:
        r = dbs.ensure(db, sid, q["n"], q["k"], q["w"], q["l"], h["wheel"], q["id"])
        if r["ub"]:
            dbs.refresh(db, sid, q)
            if r["complete"] or (r["proved"] and not catalog):
                return None
        return r
    field = "complete" if catalog else "proved"
    return one(
        db,
        f"""SELECT r.* FROM tasks r JOIN wheels h ON h.id=r.ref
          WHERE r.parent=? AND h.d=? AND NOT r.{field} ORDER BY r.touched,r.id LIMIT 1""",
        q["id"],
        p["ub"],
    )


@lru_cache(maxsize=256)
def isomorphism(n, h1, h2):
    """Ищет сохраняющую смежность биекцию двух колёс без требования сохранить выделенный цикл.

    @param n Число вершин в колесе.
    @param h1 Хорды первого основания.
    @param h2 Хорды второго основания.
    """
    # Любой изоморфизм H даёт биекцию F2, коммутирующую с перестановками копий.
    if n >= 6 and 2 * len(h1) == 2 * len(h2) == n * (n - 5):
        # При K=N−3 дополнения изоморфны в точности при совпадении длин
        # циклов с кратностями. В каждом цикле совмещаем два обхода по порядку.
        left, right = (layer_design.complement_cycles(rebuild(n, n - 3, 1, 0, h)) for h in (h1, h2))
        if tuple(map(len, left)) != tuple(map(len, right)):
            return None
        phi = [0] * n
        for a, b in zip(left, right, strict=True):
            for i, j in zip(a, b, strict=True):
                phi[i] = j
        return tuple(phi)

    import networkx as nx

    a = nx.Graph(ring(n) + h1)
    b = nx.Graph(ring(n) + h2)
    if sorted(nx.triangles(a).values()) != sorted(nx.triangles(b).values()):
        return None
    g = nx.algorithms.isomorphism.GraphMatcher(a, b)
    return tuple(g.mapping[i] for i in range(n)) if g.is_isomorphic() else None


def transfer(db, t, h):
    """Переносит малый полный каталог на изоморфное основание с повторной канонизацией.

    @param db Соединение SQLite с реестром.
    @param t Строка задачи из реестра.
    @param h Хорды фиксированного колеса в локальной нумерации.
    """
    n = t["n"]
    if not t["parent"] or (n > 10 and (t["k"] != n - 3 or n * t["w"] > 64)):
        return
    rows = db.execute(
        """SELECT id,ref,ub,graphs FROM tasks WHERE parent=? AND id!=? AND complete
                    AND NOT implicit AND graphs BETWEEN 1 AND 256 ORDER BY id LIMIT 8""",
        (t["parent"], t["id"]),
    )
    for other in rows:
        phi = isomorphism(n, wheel(db, other["ref"])[0], h)
        if phi:

            def at(x):
                """Применяет одну и ту же биекцию во всех слоях цилиндра."""
                return x // n * n + phi[x % n]

            data = [
                (other["ub"], [(at(a), at(b)) for a, b in graph(db, other["id"], i)["external"]])
                for i in range(other["graphs"])
            ]
            return other["id"], phi, data


def prepare(db, sid, t, cfg, ms):
    """Подготавливает задание и состояние для продолжения расчёта вне соединения SQLite.

    @param db Соединение SQLite с реестром.
    @param sid Номер вычислительной сессии.
    @param t Строка задачи из реестра.
    @param cfg Проверенные параметры сессии.
    @param ms Бюджет времени в миллисекундах.
    """
    journal.guard(db)
    dbs.domain(db, t)
    q = None
    catalog = cfg["strategy"] == "catalog"
    if t["kind"] == "Q":
        q = t
        if q["ub"] and not q["proved"]:
            cap = task(db, q["parent"])["ub"]
            if dbs._static_lower(q["n"], q["k"], q["w"], q["l"], cap, None) > q["lb"]:
                dbs.refresh(db, sid, q)
                if q["proved"] and not catalog:
                    return
        # Для Q в режиме доказательства сначала исключаем меньший порог
        # на надмножестве всех H с D1 ≤ текущей верхней границе P.
        if (
            q["ub"]
            and q["ub"] > q["lb"]
            and cfg["strategy"] == "proof"
            and cfg["engine"] == "auto"
            and q["attempts"] == 1
            and q["n"] * q["w"] <= 20
            and cfg.get("joint", True)
        ):
            return dict(
                t=q,
                q=q,
                key="q_sat",
                seed=cfg["seed"],
                state=b"",
                h=(),
                e=(),
                cap=task(db, q["parent"])["ub"],
                ms=ms,
                joint=False,
                implicit=False,
            )
        t = parent_task(db, sid, q, catalog)
        if not t:
            dbs.refresh(db, sid, q)
            return
    if t["kind"] == "R" and t["ub"] and not t["proved"]:
        dbs.recheck_fixed(db, sid, t)
        if t["proved"] and not catalog:
            return
    n, k, w, l = (t[x] for x in "nkwl")
    h, cap = wheel(db, t["ref"]) if t["ref"] else ((), 0)
    seed = (cfg["seed"] + 1000003 * t["id"] + 31 * t["attempts"]) % (1 << 64)
    size = n * w
    option = cfg.get("engine", "auto")
    implicit = (
        cfg.get("implicit", True)
        and w == 2
        and ((l == 1 and (k == n - 1 or (cap == 2 and n > 2 * k + 1))) or l == n - 1)
    )
    linked = None
    key = "construct"
    joint = False
    # В прежних реестрах повторяем конструкцию при улучшении верхней границы
    # или новом доказательстве уже достигнутой четвёрки. Ветви DFS сохраняются.
    improve = False
    if t["ub"] and t["ub"] > 2 and not t["proved"] and l >= w - 1 and w >= 2 and bipartite.is_base(n, k, h):
        improve = bipartite.construct(k, w, l) is not None
    elif (
        t["ub"]
        and not t["proved"]
        and (_lift_family(n, k, w, l) or prism.applies(n, k, w, l) or voltage.applies(n, k, w, l))
    ):
        candidate, goal = _selected(n, k, w, l)
        improve = t["ub"] > goal and _fixed_edges(n, w, h, candidate) is not None
    elif t["ub"] and not t["proved"] and 2 <= l < w - 1 and t["ub"] > 2:
        e = sparse_layers.construct(n, k, w, l, h)
        # Циклический старт может дать и четыре. Повтор той же четвёрки
        # вместо продолжения поиска зациклил бы открытую ветвь R.
        improve = e is not None and (t["ub"] > 4 or check(n, k, w, l, h, e)["diameter"] < t["ub"])
    elif t["ub"] and t["ub"] > 3 and not t["proved"] and layer_design.applies(n, k, w, l):
        cycles = layer_design.complement_cycles(rebuild(n, k, 1, 0, h))
        improve = t["ub"] > 4 or layer_design.design(tuple(map(len, cycles))) is not None
    elif t["ub"] and t["ub"] > 2 and not t["proved"] and _pair_family(n, k, w, l):
        if (w, l) == (3, 2) and n == 2 * k + 2 and t["ub"] > 3:
            improve = cap == 2
        elif n <= 2 * k + 1 or k % 4 in (0, 3):
            improve = _three_edges(n, k, h, cap, w, l) is not None
    elif t["ub"] and t["ub"] > 3 and not t["proved"] and l == 1 and w >= 4:
        # Используем новое основание, только если оно совпадает с фиксированным.
        special, goal = _selected(n, k, w)
        if special and t["ub"] > goal:
            base = tuple(core.canon(n, 1, special[0]))
            improve = base == pairs(h)
    if not t["ub"] or implicit or improve:
        if not implicit and not improve and w > 1 and cfg.get("reuse", True):
            linked = transfer(db, t, h)
            if linked:
                key = "transfer"
    else:
        exactable = size <= 64
        small = (w == 1 and n <= 14) or (w > 1 and size <= 16 and min(l, size - n - l) <= 1)
        if option == "exact" or (
            option == "auto"
            and exactable
            and (small or t["proved"] or cfg["strategy"] in ("proof", "catalog") or t["attempts"] % 4 == 0)
        ):
            key = "exact"
        else:
            joint = bool(q and not q["proved"] and t["attempts"] % 3 == 2 and cfg.get("joint", True))
            method = (
                option
                if option not in ("auto", "exact")
                else ["anneal", "tabu", "local"][(t["attempts"] // 5) % 3]
            )
            key = ("joint" if joint else "search") + "-" + method
        if (
            option == "auto"
            and not t["proved"]
            and t["attempts"] == 1
            and size <= 20
            and cfg["strategy"] == "proof"
        ):
            key = "sat"
            joint = False
        if key == "exact" and not exactable:
            raise ValueError("Точный перебор ограничен NW≤64")
    state, seed = checkpoint(db, t["id"], key, seed=seed)
    e = ()
    if t["ub"] and not state and key != "exact" and not improve:
        obj = graph(db, t["id"])
        h = obj["chords"]
        e = obj["external"]
    return dict(
        t=t,
        q=q,
        key=key,
        seed=seed,
        state=state,
        h=h,
        expected_h=h if t["ref"] else (),
        e=e,
        cap=cap,
        ms=ms,
        joint=joint,
        linked=linked,
        implicit=implicit,
        limit=cfg["batch"],
        steps=cfg.get("steps", 0),
        nodes=cfg.get("nodes", 0),
        affine=cfg.get("affine", True),
    )


@journal.atomic
def expand(db, jobs, slots):
    """Распределяет свободные места между независимыми ветвями и траекториями.

    @param db Соединение SQLite с реестром.
    @param jobs Список подготовленных заданий.
    @param slots Число свободных мест в пакете.
    """
    # Не менять схему деления уже идущего перебора. Пропущенные длины не закрываются.
    available = slots - len(jobs)
    result = []
    for job in jobs:
        t = job["t"]
        if job["key"] != "exact" or t["w"] != 1 or job["state"]:
            result.append(job)
            continue
        tid = t["id"]
        exists = one(db, "SELECT 1 FROM branches WHERE task=? LIMIT 1", tid)
        if not exists and (not available or t["n"] < 10 or t["k"] >= t["n"] - 2):
            result.append(job)
            continue
        if not exists:
            db.executemany(
                "INSERT INTO branches(task,length) VALUES(?,?)",
                [(tid, x) for x in range((t["k"] + 1) // 2, t["n"] // 2 + 1)],
            )
        journal.check_progress(db, t)
        rows = db.execute(
            "SELECT length FROM branches WHERE task=? AND NOT done ORDER BY visits,length DESC LIMIT ?",
            (tid, available + 1),
        ).fetchall()
        if not rows:
            raise ValueError("Отсутствуют открытые ветви неоконченного поиска")
        for row in rows:
            ell = row["length"]
            state, _ = checkpoint(db, tid, f"exact:{ell}")
            result.append(dict(job, anchor_length=ell, state=state))
        available -= len(rows) - 1
    # Остаток пула отдаём независимым траекториям с разными состояниями.
    candidates = [j for j in jobs if j["key"].startswith(("search-", "joint-"))]
    for lane in range(slots - len(result) if candidates else 0):
        job = candidates[lane % len(candidates)]
        ident = 1 + lane // len(candidates)
        ckey = job["key"] + f"/{ident}"
        state, seed = checkpoint(
            db, job["t"]["id"], ckey, seed=(job["seed"] + ident * 0x9E3779B97F4A7C15) % (1 << 64)
        )
        replica = dict(job, replica=ckey, state=state, seed=seed)
        if not state and not job["e"] and job["t"]["ub"]:
            start = graph(db, job["t"]["id"])
            replica.update(h=start["chords"], e=start["external"])
        result.append(replica)
    return result


def _voltage_edges(n, w, h):
    """Проверяет разметку известной конструкции перед применением её переходов."""
    return _fixed_edges(n, w, h, voltage.example(n))


def _fixed_edges(n, w, h, candidate):
    """Возвращает только переходы, совместимые с зафиксированной нумерацией H."""
    if candidate is None:
        return None
    chords, edges = candidate
    target, raw = pairs(h), pairs(chords)
    if target != raw and tuple(core.canon(n, 1, raw)) != target:
        return None
    return _translate(n, raw, target, edges)


def _prism_edges(n, k, l, h):
    """Для произвольного H проверяем условие упаковки только на самом H."""
    edges = _fixed_edges(n, 2, h, prism.candidate(n, k, l))
    if edges is not None:
        return edges
    perm = prism.fixed(rebuild(n, k, 1, 0, h))
    if perm:
        return tuple((i, n + (v + s) % n) for i, v in enumerate(perm) for s in range(l))
    if perm == () and l == 1:
        return tuple((i, n + i) for i in range(n))
    return None


def _three_edges(n, k, h, cap, w=3, l=2):
    """Сохраняет H. Для большого основания используем явный пример лишь при совпадении."""
    if cap != 2:
        return None
    if (w, l) == (3, 2) and (n % (n - k) == 0 or (n - k >= 5 and k <= 2 * (n - k) - 3)):
        adj = rebuild(n, k, 1, 0, h)
        groups = multipartite.parts(adj, k)
        if groups:
            return multipartite.construct(groups)
        special = color_obstruction.construct(adj)
        if special:
            return special
    if n == 2 * k + 2:
        if k % 4 in (1, 2):
            return flip_pairs.edges(n, range(n))
        if n <= 80:
            perm = flip_pairs.find(rebuild(n, k, 1, 0, h))
            if perm == () and (w, l) != (3, 2):
                return None
            if perm is not None:
                return flip_pairs.edges(n, perm or range(n))
    example, _ = _three_choice(n, k)
    if example is None:
        return None
    if (edges := _fixed_edges(n, 3, h, example)) is not None:
        return edges
    if n <= 40 and n <= 2 * k + 1:
        adj = rebuild(n, k, 1, 0, h)
        perm = cover_pairs.find(adj)
        if perm:
            return flip_pairs.edges(n, perm)
        if (w, l) == (3, 2) and n <= 16:
            return cover_pairs.cyclic(adj)
    return None


def _block_edges(n, k, w, h):
    """Переносит переходы на фиксированное основание только при совпадении хорд."""
    if layer_pairs.applies(n, k, w, 1):
        return layer_pairs.construct(n, w, h)
    special, _ = _selected(n, k, w)
    if (edges := _fixed_edges(n, w, h, special)) is not None:
        return edges
    if n == 2 * w - 1 and k == n - 3:
        return layer_odd.fallback(n, w, h)
    return layer_blocks.construct(n, k, w, h) or unequal_groups.construct(n, k, w, h)


def work(job):
    """Выполняет вычислительную часть задания без публикации результатов.

    @param job Выданное задание с состоянием поиска.
    """
    start = time.monotonic()
    t = job["t"]
    n, k, w, l = (t[x] for x in "nkwl")
    key = job["key"]
    h = job["h"]
    if key == "exact" and h != job.get("expected_h"):
        raise ValueError("Родитель не соответствует выданному заданию точного поиска")
    results = []
    state = b""
    done = False
    stats = {}
    artifact = b""
    if key in ("sat", "q_sat"):
        from . import sat

        threshold = t["ub"] - 1
        method = "SAT"
        attempt = sat.solve(
            n,
            k,
            w,
            l,
            h if w > 1 and key == "sat" else None,
            cap=job["cap"],
            target=threshold,
            ms=job["ms"],
            conflicts=1500,
        )
        artifact = attempt["artifact"]
        stats = dict(attempt["stats"], outcome=attempt["status"], threshold=threshold, verified=False)
        if artifact:
            evidence = sat.replay(artifact)
            stats.update(verified=evidence["verified"])
            if evidence["verified"] and evidence["status"] == "SAT":
                results = [verified(n, k, w, l, evidence["chords"], evidence["external"])]
    elif key == "transfer":
        source, phi, data = job["linked"]
        method = "Перенос изоморфизма"
        stats = dict(source=source, mapping=phi)
        results = [verified(n, k, w, l, h, e, d) for d, e in data]
        done = True
    elif key == "exact":
        method = "Точный перебор"
        opt = {"nodes": job["nodes"]} if job["nodes"] else {}
        if "anchor_length" in job:
            opt["anchor_length"] = job["anchor_length"]
        from . import six_catalog

        out = six_catalog.batch(job)
        if out is None:
            out = core.exact(n, k, w, l, h, t["ub"], job["ms"], job["limit"], job["state"], opt)
        stats = dict(out["stats"], nodes=out["nodes"], leaves=out["leaves"], pruned=out["pruned"])
        done = out["done"]
        if not done:
            state = out["state"]
        for d, edges in out["solutions"]:
            results.append(verified(n, k, w, l, edges if w == 1 else h, edges if w > 1 else (), d))
    elif job["implicit"]:
        method = "Неявный каталог"
        results = [verified(n, k, w, l, h, virtual_at(n, l, 0), 3 if l == 1 and k < n - 1 else 2)]
        done = True
    elif (
        key == "construct"
        and not job["state"]
        and 2 <= l < w - 1
        and (edges := sparse_layers.construct(n, k, w, l, h)) is not None
    ):
        method = "Конструкция"
        stats = dict(construction="sparse_layers")
        results = [verified(n, k, w, l, h, edges)]
    elif (
        key == "construct"
        and not job["state"]
        and w >= 2
        and l >= w - 1
        and bipartite.is_base(n, k, h)
        and (edges := bipartite.construct(k, w, l)) is not None
    ):
        method = "Конструкция"
        stats = dict(construction="bipartite")
        results = [verified(n, k, w, l, h, edges, 2)]
    elif (
        key == "construct"
        and not job["state"]
        and prism.applies(n, k, w, l)
        and (edges := _prism_edges(n, k, l, h)) is not None
    ):
        method = "Конструкция"
        stats = dict(construction="prism")
        results = [verified(n, k, w, l, h, edges)]
    elif (
        key == "construct"
        and not job["state"]
        and (kind := _lift_family(n, k, w, l))
        and (edges := _fixed_edges(n, w, h, _lift(kind, n, k, w, l))) is not None
    ):
        method = "Конструкция"
        stats = dict(construction=kind)
        results = [verified(n, k, w, l, h, edges, 2)]
    elif (
        key == "construct"
        and not job["state"]
        and voltage.applies(n, k, w, l)
        and (edges := _voltage_edges(n, w, h)) is not None
    ):
        method = "Конструкция"
        stats = dict(construction="voltage")
        results = [verified(n, k, w, l, h, edges, 3)]
    elif (
        key == "construct"
        and not job["state"]
        and _pair_family(n, k, w, l)
        and (edges := _three_edges(n, k, h, job["cap"], w, l)) is not None
    ):
        if (w, l) != (3, 2):
            from .extend_pairs import expand as extend_layers

            edges = extend_layers(n, w, l, edges)
        method = "Конструкция"
        stats = dict(construction="three_layers")
        results = [verified(n, k, w, l, h, edges)]
    elif (
        key == "construct"
        and not job["state"]
        and w >= 3
        and l >= w - 1
        and t["lb"] == 3
        and job["cap"] == 2
    ):
        # Между каждой парой слоёв есть биекция. В своём слое нужны
        # не более двух шагов до прообраза цели, затем ещё один переход.
        from .extend_pairs import expand as extend_layers

        perm = range(n) if n % 2 else [i ^ 1 for i in range(n)]
        edges = extend_layers(n, w, l, flip_pairs.edges(n, perm))
        method = "Конструкция"
        stats = dict(construction="matched_layers")
        results = [verified(n, k, w, l, h, edges, 3)]
    elif key == "construct" and not job["state"] and layer_design.applies(n, k, w, l):
        method = "Конструкция"
        e, stats = layer_lift.construct(n, k, w, h)
        witness = verified(n, k, w, l, h, e, 3 if stats["design"] == "found" else None)
        if witness[2] > 4:
            raise ValueError("Нарушена оценка диаметра для доминирующих пар")
        results = [witness]
    elif (
        key == "construct"
        and not job["state"]
        and l == 1
        and w >= 4
        and (edges := _block_edges(n, k, w, h)) is not None
    ):
        method = "Конструкция"
        stats = dict(construction="layer_blocks")
        results = [verified(n, k, w, l, h, edges)]
    elif (
        key == "construct"
        and not job["state"]
        and l == 1
        and w >= 4
        and job["cap"] == 2
        and t["lb"] >= 4
        and (edges := layer_coloring.construct(n, k, w, h)) is not None
    ):
        method = "Конструкция"
        stats = dict(construction="layer_coloring")
        results = [verified(n, k, w, l, h, edges, 4)]
    else:
        initial = key == "construct"
        method = "Конструкция" if initial else key
        opts = {} if initial else dict(method=key.split("-")[1], joint=job["joint"], steps=job["steps"])
        target = t["lb"] if not t["proved"] else 0
        if job["joint"]:
            target = job["q"]["lb"]
        out = core.search(
            n,
            k,
            w,
            l,
            h,
            job["e"],
            job["cap"],
            target,
            0 if initial else job["ms"],
            job["seed"],
            job["state"],
            opts,
        )
        h, e, d = out["chords"], out["external"], out["diameter"]
        stats = dict(out["stats"], steps=out["steps"], accepted=out["accepted"], seed=job["seed"])
        if (
            initial
            and w == 2
            and n <= 63
            and d > target
            and job["affine"]
            and target in (2, 3)
            and pairs(((a + 1) % n, (b + 1) % n) for a, b in h) == pairs(h)
        ):
            # На малой орбите перебираем аффинные образы без фиксированных ответов.
            affine = core.affine(n, h, l, target, 1200000 if n <= 27 else 25000)
            if not affine and target == 2 and d > 3:
                affine = core.affine(n, h, l, 3, 2000)
            if affine:
                e = affine
                d = core.diameter(n * w, all_edges(n, w, h, e), "auto")
                stats["affine"] = True
        if not initial:
            state = out["state"]
        results.append(verified(n, k, w, l, h, e, d))
    # При полной внешней степени все переходы вынуждены независимо от
    # способа построения. Для фиксированного H каталог содержит один граф.
    if key == "construct" and ((w == 1 and k == n - 1) or (w > 1 and l == n * (w - 1))):
        done = True
    output = dict(
        results=results,
        stats=stats,
        done=done,
        method=method,
        artifact=artifact,
        state=state,
        elapsed=time.monotonic() - start,
    )

    output["receipt"] = _receipt(job, output)
    return output


def _receipt(job, out):
    """Связывает параметры выданного задания с полями возвращённого пакета.

    @param job Выданное задание с состоянием поиска.
    @param out Ответ вычислителя для данного задания.
    """
    t = job["t"]
    return journal.digest(
        [
            [t[x] for x in ("id", "kind", "n", "k", "w", "l", "ref", "ub")],
            job["key"],
            job.get("anchor_length"),
            job.get("replica"),
            job["seed"],
            job["cap"],
            job["h"],
            job.get("e"),
            job["implicit"],
            job["joint"],
            out["method"],
            out["stats"].get("mapping"),
            out["stats"].get("source"),
            hashlib.sha256(job["state"]).hexdigest(),
            hashlib.sha256(out["state"]).hexdigest(),
            hashlib.sha256(out["artifact"]).hexdigest(),
            out["done"],
            out["stats"].get("nodes"),
            out["results"],
        ]
    )


def _publish_joint(db, sid, q, witness, method):
    """Проверяет основание совместно найденного решения и направляет граф в соответствующую ветвь R.

    @param db Соединение SQLite с реестром.
    @param sid Номер вычислительной сессии.
    @param q Запись общей задачи Q.
    @param witness Найденный граф с общим для всех слоёв набором хорд.
    @param method Метод получения результата.
    """
    n, k, w, l = (q[x] for x in "nkwl")
    p = task(db, q["parent"])
    h = witness[0]
    wh = verified(n, k, 1, 0, h, ())
    if wh[2] > p["ub"]:
        return False
    if not p["complete"]:
        dbs.publish(db, sid, p, [wh], method, 0, {})
    ref = dbs.remember(db, n, k, h, wh[2])
    r = dbs.ensure(db, sid, n, k, w, l, ref, q["id"])
    if not r["complete"]:
        dbs.publish(db, sid, r, [witness], method, 0, {})
    return True


@journal.atomic
def commit(db, sid, job, out):
    """Сверяет ответ работника с заданием и публикует изменения реестра.

    @param db Соединение SQLite с реестром.
    @param sid Номер вычислительной сессии.
    @param job Выданное задание с состоянием поиска.
    @param out Ответ вычислителя для данного задания.
    """
    if out.get("receipt") != _receipt(job, out):
        raise ValueError("Результат не соответствует выданному пакету")
    # При разбиении done ниже станет признаком завершения всей задачи.
    finished = out["done"]
    if finished and out["state"]:
        raise ValueError("У завершённого пакета осталось состояние продолжения")
    out = dict(out, stats=out["stats"].copy())
    t = task(db, job["t"]["id"])
    key = job["key"]
    if any(job["t"][x] != t[x] for x in ("kind", "n", "k", "w", "l", "ref")):
        raise ValueError("Изменилась область пакета")
    if t["ref"] and (job["h"], job["cap"]) != wheel(db, t["ref"]):
        raise ValueError("Подменено колесо пакета R")
    if key == "exact":
        if not t["ub"] or job["t"]["ub"] < t["ub"] or (t["kind"] == "P" and job["h"]):
            raise ValueError("Подмена исходного порога или колеса точного поиска")
        split = one(db, "SELECT 1 FROM branches WHERE task=? LIMIT 1", t["id"])
        if bool(split) != ("anchor_length" in job) or (
            split and job["anchor_length"] not in journal.lengths(t)
        ):
            raise ValueError("Пакет вне разбиения задачи")
    if job["joint"]:
        witness = out["results"][0]
        if witness[0] != job["h"]:
            # Результат с другим родителем не доказывает ничего про исходный R.
            if t["parent"] != job["q"]["id"]:
                raise ValueError("Подменена сводная задача совместного поиска")
            _publish_joint(db, sid, task(db, t["parent"]), witness, "Совместный поиск")
            out["results"] = []
    if not t["complete"]:
        if key == "exact":
            journal.check_progress(db, t)
            journal.progress(db, t, job, out)
        if "anchor_length" in job:
            ell = job["anchor_length"]
            key = f"exact:{ell}"
            db.execute(
                "UPDATE branches SET visits=visits+1,done=? WHERE task=? AND length=?",
                (out["done"], t["id"], ell),
            )
            out["stats"]["anchor_length"] = ell
            out["done"] = not one(db, "SELECT 1 FROM branches WHERE task=? AND NOT done LIMIT 1", t["id"])
        if out["artifact"]:
            from .evidence import verify_artifact

            data = out["artifact"]
            proof = verify_artifact(db, t, data)
            sha = hashlib.sha256(data).digest()
            db.execute(
                "INSERT OR IGNORE INTO artifacts(task,kind,digest,data) VALUES(?,?,?,?)",
                (t["id"], "sat", sha, data),
            )
            if proof["status"] == "UNSAT" and proof["params"]["target"] + 1 > t["lb"]:
                import json

                dbs.changes(db, sid, t)
                t["lb"] = proof["params"]["target"] + 1
                cert = json.loads(t["cert"]) + [dict(id="sat_rup", v=1, lb=t["lb"], digest=sha.hex())]
                t["cert"] = dbs.js(cert)
        if key == "q_sat":
            method = "Совместная SAT-модель"
            if out["results"] and _publish_joint(db, sid, t, out["results"][0], method):
                t = task(db, t["id"])
            dbs._refresh_checked(db, sid, t, method, out["elapsed"], out["stats"])
            return
        if out["done"]:
            db.execute("DELETE FROM checkpoints WHERE task=?", (t["id"],))
        elif finished:
            # Последний пакет одной части, другие части ещё открыты.
            checkpoint(db, t["id"], key, b"")
        dbs._publish_checked(
            db,
            sid,
            t,
            out["results"],
            out["method"],
            out["elapsed"],
            out["stats"],
            out["done"],
            job["implicit"],
        )
        if not finished:
            checkpoint(db, t["id"], job.get("replica", key), out["state"], job["seed"])
