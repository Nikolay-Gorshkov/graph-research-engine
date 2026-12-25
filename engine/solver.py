"""Подготовка пакетов вне рабочих потоков и публикация результатов одним писателем."""

import hashlib
import time
from functools import lru_cache

from . import _native as core
from . import archive as dbs
from . import journal
from .archive import checkpoint, graph, one, task, wheel
from .codec import all_edges, pairs, ring, virtual_at
from .verify import check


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
    if raw != h:
        for step in (1, -1):
            for start in range(n):
                pi = [(step * i + start) % n for i in range(n)]
                if pairs((pi[a], pi[b]) for a, b in raw) == h:

                    def apply(a):
                        """Меняет локальный номер вершины, сохраняя номер её слоя."""
                        return a // n * n + pi[a % n]

                    e = [(apply(a), apply(b)) for a, b in e]
                    break
            else:
                continue
            break
        else:
            raise ValueError("Не найден перенос нумерации")
    return h, tuple(core.canon(n, w, e))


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
    if not t["parent"] or n > 10:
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
    if not t["ub"] or implicit:
        if not implicit and w > 1 and cfg.get("reuse", True):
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
    if t["ub"] and not state and key != "exact":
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
        done = initial and ((w == 1 and k == n - 1) or (w > 1 and l == n * (w - 1)))
        results.append(verified(n, k, w, l, h, e, d))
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
