"""Парный опыт с двумя независимыми сборками GRE.

После ./setup.sh запустить .venv/bin/python -B research/benchmark_layers.py --out build/comparison.
Сборка базы через git archive и CMake Release выполняется автоматически. Ключ --verify-coloring
проверяет все случаи теоремы docs/layer_coloring.md в пределах NW ≤ 4096.

На каждом входе — новая SQLite. Время start_us включает регистрацию задачи, prepare, work,
commit и фиксацию транзакции. Для Q включено также создание P, для R заранее задано
каноническое H. Время extra_us — один пакет отжига, если минимум не доказан на старте.
construct_us и work_us — медианы пяти повторов последнего стартового пакета с прогретыми
кэшами, соответственно до вызова verified и до возврата из work. DFS — отдельный опыт
на фиксированном H до первого свидетеля, исчерпания или лимита узлов. LIMIT не даёт вывода.
Отдельные CSV содержат восемь траекторий из одной начальной позиции и контрольный проход
с отключённым layer_coloring. Двенадцать задач Q при W=3, L=2 и N=2K+2 вынесены в отдельные
таблицы с суффиксом three. Сохраняются все 75 основных входов. Из четырёх исходных контролей
три теперь покрыты отдельными правилами или конструкциями, оставшийся проверяется на равенство. Выборка целевая, повторы не являются новыми задачами.
"""

import argparse
import csv
import hashlib
import json
import platform
import sqlite3
import statistics
import subprocess
import sys
import tempfile
from itertools import combinations
from pathlib import Path
from time import perf_counter_ns

BASE = "e8807e4f0a169b48febe80bc7c8c80a197b9c954"
ROOT = Path(__file__).resolve().parents[1]
SEED, STEPS, NODES = 20261229, 1000, 100_000
CLOCKS = ("start_us", "construct_us", "work_us", "extra_us", "dfs_us")


def trials():
    """Параметры P, Q и фиксированные основания R. Положительный порог задаёт отдельный опыт DFS."""
    for n in range(34, 47, 2):
        yield "cubic", n, 3, 1, 0, (), 0
    for w in range(4, 13):
        yield "critical", 2 * w - 2, 2 * w - 5, w, 1, (), 0
    for k in range(4, 17, 2):
        yield "four", 2 * k + 3, k, 4, 3, (), 0
    for w in range(4, 10):
        yield "three_per_layer", 3 * (w - 1), 2 * w - 4, w, 1, (), 0
    for w in (4, 5, 6, 9):
        for excess in (0, 2):
            n = 2 * (w - 1) + excess
            yield "dense", n, n - 2, w, 1, (), 0
    for n, w in [(4, 5), (4, 8), (6, 9), (6, 12), (4, 9), (4, 10), (5, 12)]:
        yield "complete", n, n - 1, w, 1, (), 0
    for n, w in [(6, 15), (8, 25), (10, 35)]:
        yield "support", n, n - 1, w, 1, (), 0
    for w in (4, 5, 6, 7):
        yield "four_per_layer", 4 * (w - 1), 2 * w - 4, w, 1, (), 0
    yield "three_dense", 8, 4, 3, 2, (), 0
    yield "control", 10, 4, 5, 2, (), 0
    yield "moore_two", 16, 4, 4, 3, (), 0
    yield "quartic", 14, 4, 6, 2, (), 0
    # Во всех задачах R обе версии получают одно и то же конкретное колесо.
    for n, k, w, steps in [
        (30, 8, 5, (2, 7, 13)),
        (31, 10, 6, (2, 3, 4, 11)),
        (10, 6, 5, (2, 3)),
        (14, 8, 6, (2, 3, 4)),
    ]:
        yield "capacity", n, k, w, 1, steps, 3 if n * w <= 64 else 0
    for lengths in [(6,), (3, 3), (8,), (10,), (3, 7), (4, 6), (4, 4, 4), (4, 8), (6, 6)]:
        n = sum(lengths)
        yield "fixed", n, n - 3, n // 2 + 1, 1, lengths, 3 if n <= 10 else 0
    for n, k, w, l, steps, threshold in [
        (11, 4, 4, 3, (3,), 2),
        (15, 6, 4, 3, (2, 4), 2),
        (8, 3, 4, 1, (4,), 3),
        (8, 4, 5, 1, (2,), 3),
        (8, 4, 3, 2, (2,), 2),
        (4, 3, 3, 1, (2,), 3),
        (6, 4, 3, 1, (2,), 3),
    ]:
        yield "circulant", n, k, w, l, steps, threshold


def fixture(group, n, data):
    """Фиксирует пробное H без обращения к конструктору сравниваемой версии."""
    pairs = list(combinations(range(n), 2))
    if group in ("circulant", "capacity"):
        return [(i, j) for i, j in pairs if min(j - i, n + i - j) in data]
    missing = set()
    a = 0
    for length in data:
        missing.update((u, u + 1) for u in range(a, a + length - 1))
        missing.add((a, a + length - 1))
        a += length

    # Перебор порядка с фиксированной первой вершиной нужен лишь для n <= 12.
    def path(seq):
        if len(seq) == n:
            return seq if (0, seq[-1]) not in missing else None
        for v in range(1, n):
            if v not in seq and tuple(sorted((v, seq[-1]))) not in missing:
                result = path(seq + [v])
                if result:
                    return result

    order = path([0])
    return [
        (i, j)
        for i, j in pairs
        if j - i not in (1, n - 1) and tuple(sorted((order[i], order[j]))) not in missing
    ]


def packet(db, task, cfg):
    """Выполняет один полный пакет с записью в реестр."""
    from engine import archive, solver

    job = solver.prepare(db, 1, task, cfg, 0)
    out = solver.work(job)
    solver.commit(db, 1, job, out)
    return job, out, archive.task(db, task["id"])


def micro(job, reference):
    """Повторяет выданное задание. Отмечает вход в verified, сохраняя проверку и результат."""
    from engine import solver

    check = solver.verified
    times, durations = [], []

    def timed(*args, **kwargs):
        times.append(perf_counter_ns() - start)
        return check(*args, **kwargs)

    solver.verified = timed
    try:
        for i in range(5):
            start = perf_counter_ns()
            out = solver.work(job)
            durations.append(perf_counter_ns() - start)
            if out["results"] != reference or len(times) != i + 1:
                raise ValueError("Невоспроизводимый свидетель или изменённый путь проверки")
    finally:
        solver.verified = check
    return statistics.median(times) / 1000, statistics.median(durations) / 1000


def dfs(n, k, w, l, h, threshold):
    """Решает одинаковую пороговую задачу на каждом H с общим пределом узлов."""
    from engine import _native, verify

    start = perf_counter_ns()
    result = _native.exact(n, k, w, l, h, threshold, 60_000, 1, b"", {"nodes": NODES})
    elapsed = (perf_counter_ns() - start) / 1000
    for d, e in result["solutions"]:
        if d > threshold:
            raise ValueError("Превышен порог")
        verify.check(n, k, w, l, h, e, d)
    status = "SAT" if result["solutions"] else "UNSAT" if result["done"] else "LIMIT"
    if status == "LIMIT" and result["nodes"] < NODES:
        raise TimeoutError("Сработал временной предел DFS")
    return dict(
        threshold=threshold,
        status=status,
        nodes=result["nodes"],
        leaves=result["leaves"],
        pruned=result["pruned"],
        bound=result["stats"]["bound"],
        dfs_us=elapsed,
    )


def measure(db, trajectories, group, n, k, w, l, data, threshold):
    """Сравнивает старт и один дополнительный пакет. Не использует результаты других задач."""
    from engine import archive, audit, solver

    cfg = dict(engine="anneal", strategy="proof", batch=64, seed=SEED, steps=STEPS, joint=False)
    kind = "R" if data else "P" if w == 1 else "Q"
    with db:
        db.execute("INSERT INTO sessions(id,started,status) VALUES(1,'benchmark','running')")
        if data:
            h, _, diam, _ = solver.verified(n, k, 1, 0, fixture(group, n, data), ())
            ref = archive.remember(db, n, k, h, diam)
    start = perf_counter_ns()
    with db:
        if data:
            t = archive.ensure(db, 1, n, k, w, l, ref)
        else:
            t = archive.ensure(db, 1, n, k)
        job, out, first = packet(db, t, cfg)
        cap = diam if data else first["ub"]
        if kind == "Q":
            t = archive.ensure(db, 1, n, k, w, l, parent=first["id"])
            job, out, first = packet(db, t, cfg)
    start_us = (perf_counter_ns() - start) / 1000
    final, steps, extra_us = first, 0, 0
    if not first["proved"]:
        start = perf_counter_ns()
        with db:
            job2, out2, final = packet(db, first, cfg)
        extra_us = (perf_counter_ns() - start) / 1000
        steps = out2["stats"]["steps"]
        if job2["key"] != "search-anneal" or not 0 <= steps <= STEPS:
            raise ValueError("Изменился метод или бюджет")
        if job2["state"] or job2["seed"] != job["seed"] + 31:
            raise ValueError("Изменилось исходное состояние поиска")
        if trajectories is not None:
            trajectories.append((group, job2, out2))
    audit.audit(db)
    if first["complete"] or (data and job["h"] != h) or job["key"] != "construct":
        raise ValueError("Неожиданный тип старта, полнота или подмена основания")
    construct_us, work_us = micro(job, out["results"])
    chords, external, _, _ = out["results"][0]
    row = dict(
        family=group,
        kind=kind,
        n=n,
        k=k,
        w=w,
        l=l,
        data="+".join(map(str, data)),
        seed=job["seed"],
        cap=cap,
        h_sha256=hashlib.sha256(json.dumps(chords).encode()).hexdigest(),
        e_sha256=hashlib.sha256(json.dumps(external).encode()).hexdigest(),
        rules="+".join(s["id"] for s in json.loads(first["cert"]) if s["lb"] == first["lb"]),
        lb=first["lb"],
        ub=first["ub"],
        proved=first["proved"],
        provisional=first["provisional"],
        steps=steps,
        final_ub=final["ub"],
        final_proved=final["proved"],
        start_us=start_us,
        construct_us=construct_us,
        work_us=work_us,
        extra_us=extra_us,
    )
    if threshold:
        row.update(dfs(n, k, w, l, h, threshold))
    return row


def sensitivity(trajectories):
    """Сравнивает независимые запуски из одного состояния, без публикации повторных пакетов."""
    from engine import solver

    for group, job, first in trajectories:
        task = job["t"]
        for i in range(8):
            seed = job["seed"] + 100003 * i
            packet = first if not i else solver.work(dict(job, seed=seed))
            yield dict(
                family=group,
                n=task["n"],
                k=task["k"],
                w=task["w"],
                l=task["l"],
                h_sha256=hashlib.sha256(json.dumps(job["h"]).encode()).hexdigest(),
                seed=seed,
                steps=packet["stats"]["steps"],
                ub=packet["results"][0][2],
            )


def worker(extra, disable_coloring):
    """Загружает один вариант из текущего каталога и проверяет происхождение модулей."""
    root = Path.cwd()
    sys.path.insert(0, str(root))
    from engine import _native, archive, solver

    if disable_coloring:
        from engine import layer_coloring

        layer_coloring.construct = layer_coloring.candidate = lambda *args: None

    native = Path(_native.__file__).resolve()
    for module in (archive, solver, _native):
        if Path(module.__file__).resolve().parent != root / "engine":
            raise ValueError("Смешаны две сборки")
    sources = sorted((*root.glob("cpp/*.cpp"), *root.glob("cpp/*.hpp")))
    if any(src.stat().st_mtime_ns > native.stat().st_mtime_ns for src in sources):
        raise ValueError("Сначала пересоберите расширение")
    digest = hashlib.sha256()
    for f in sources + sorted(root.glob("engine/*.py")):
        digest.update(f.name.encode() + b"\0" + f.read_bytes())
    rows = []
    trajectories = [] if extra else None
    for case in trials():
        with tempfile.TemporaryDirectory() as tmp, archive.writer(tmp) as db:
            rows.append(measure(db, trajectories, *case))
    if not disable_coloring:
        for k in range(3, 15):
            with tempfile.TemporaryDirectory() as tmp, archive.writer(tmp) as db:
                rows.append(measure(db, trajectories, "three", 2 * k + 2, k, 3, 2, (), 0))
    print(
        json.dumps(
            dict(
                native=hashlib.sha256(native.read_bytes()).hexdigest(),
                sources=digest.hexdigest(),
                rows=rows,
                seeds=list(sensitivity(trajectories or [])),
            )
        )
    )


def compare(base, out):
    """Чередует версии, проверяет повторяемость нетайминговых столбцов, сохраняет все наблюдения."""
    meta = dict(
        commit=BASE,
        python=platform.python_version(),
        platform=platform.platform(),
        sqlite=sqlite3.sqlite_version,
        seed=SEED,
        steps=STEPS,
        nodes=NODES,
    )
    versions = {"base": base, "branch": ROOT, "no_coloring": ROOT}
    records, hashes, signatures, seeds = [], {}, {}, []
    sequence = ["base", "branch", "branch", "base", "branch", "base", "base", "branch", "no_coloring"]
    for i, name in enumerate(sequence, 1):
        command = [sys.executable, "-IB", str(Path(__file__).resolve()), "--worker"]
        if name == "no_coloring":
            command.append("--disable-coloring")
        elif name not in signatures:
            command.append("--extra")
        run = json.loads(subprocess.check_output(command, cwd=versions[name]))
        rows = run.pop("rows")
        seeds.extend(dict(version=name, **row) for row in run.pop("seeds"))
        signature = [{k: v for k, v in row.items() if k not in CLOCKS} for row in rows]
        if hashes.setdefault(name, run) != run or signatures.setdefault(name, signature) != signature:
            raise ValueError("Изменились исходники, бинарный модуль или результат при повторении")
        records.extend(dict(run=i, version=name, **row) for row in rows)
    if hashes["base"]["native"] == hashes["branch"]["native"]:
        raise ValueError("Одинаковые бинарные модули в двух вариантах")
    if hashes["no_coloring"] != hashes["branch"]:
        raise ValueError("Контрольное отключение должно использовать ту же сборку")
    for a, b in zip(signatures["base"], signatures["branch"], strict=True):
        if any(a[k] != b[k] for k in ("family", "n", "k", "w", "l", "data", "seed")):
            raise ValueError("Несовпадение условий")
        if a["kind"] == "R" and (a["cap"], a["h_sha256"]) != (b["cap"], b["h_sha256"]):
            raise ValueError("Не совпадают основания H")
        if not (a["provisional"] or b["provisional"]):
            if max(a["lb"], b["lb"]) > min(a["final_ub"], b["final_ub"]):
                raise ValueError("Нижняя граница противоречит свидетелю другой версии")
        if {a.get("status"), b.get("status")} == {"SAT", "UNSAT"}:
            raise ValueError("Несовместимые результаты порогового поиска")
        if a["family"] == "control" and a != b:
            raise ValueError("В отрицательном контроле изменилось поведение")
    out.mkdir(parents=True, exist_ok=True)
    ablation = [r for r in records if r["version"] == "no_coloring"]
    records = [r for r in records if r["version"] != "no_coloring"]
    for name, table in [
        ("benchmark_layers.csv", [r for r in records if r["family"] != "three"]),
        ("benchmark_layers_seeds.csv", [r for r in seeds if r["family"] != "three"]),
        ("benchmark_layers_ablation.csv", ablation),
        ("benchmark_layers_three.csv", [r for r in records if r["family"] == "three"]),
        ("benchmark_layers_three_seeds.csv", [r for r in seeds if r["family"] == "three"]),
    ]:
        with (out / name).open("w", newline="") as file:
            fields = list(dict.fromkeys(k for row in table for k in row))
            writer = csv.DictWriter(file, fields, lineterminator="\n")
            writer.writeheader()
            writer.writerows(table)
    (out / "benchmark_layers.json").write_text(json.dumps(dict(**meta, builds=hashes), indent=2) + "\n")
    summarize(out)


def summarize(out):
    """Печатает число доказательств и медианы времени для одного входа каждой серии."""
    with (out / "benchmark_layers.csv").open() as file:
        rows = list(csv.DictReader(file))
    print("Серия  Вариант  Задач  Доказано(старт/поиск)  Шагов  Конструктор/старт/всего (мкс)")
    for family in [*dict.fromkeys(r["family"] for r in rows), "all"]:
        for variant in ("base", "branch"):
            groups = {}
            for row in rows:
                if row["version"] == variant and family in (row["family"], "all"):
                    key = tuple(row[k] for k in ("kind", "n", "k", "w", "l", "data"))
                    groups.setdefault(key, []).append(row)
            if any(len(g) != 4 for g in groups.values()):
                raise ValueError("Ожидалось четыре повтора на вход")
            timings = []
            for fields in [("construct_us",), ("start_us",), ("start_us", "extra_us")]:
                per_case = [
                    statistics.median(sum(float(r[f]) for f in fields) for r in g) for g in groups.values()
                ]
                timings.append(round(statistics.median(per_case), 1))
            counts = [
                sum(int(g[0][f]) for g in groups.values()) for f in ("proved", "final_proved", "steps")
            ]
            print(family, variant, len(groups), *counts, *timings)


def verify_coloring():
    """Проверяет все порядки теоремы при NW≤4096 независимым от конструктора ядром C++."""
    sys.path.insert(0, str(ROOT))
    from engine import _native, codec, layer_coloring, rules, verify

    count = 0
    for w in range(5, 46):
        m = w - 1
        k = 2 * m - 2
        for n in range(2 * m + 2, min(m * m, 4096 // w) + 1):
            if (n * w) % 2 or n == 3 * m or (m, n) == (4, 16):
                continue
            h, e = layer_coloring.candidate(n, k, w)
            verify.rebuild(n, k, 1, 0, h)
            if {x for edge in e for x in edge} != set(range(n * w)) or 2 * len(e) != n * w:
                raise ValueError(f"Неправильные квоты паросочетания при {n=}, {w=}")
            if any(x // n == y // n for x, y in e):
                raise ValueError(f"Внутрислойная пара при {n=}, {w=}")
            d1 = _native.diameter(n, codec.ring(n) + h)
            d2 = _native.diameter(n * w, codec.all_edges(n, w, h, e))
            lb = rules.bound(n, k, w, 1, cap=d1)[0]
            if (d1, d2, lb) != (2, 4, 4):
                raise ValueError(f"Несовпадение при {n=}, {w=}, {d1=}, {d2=}, {lb=}")
            count += 1
        print(f"W={w}, проверено с начала прохода {count}", flush=True)


def main():
    """Собирает эталон из git archive в пустом каталоге и запускает сравнение."""
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--out", type=Path, default=ROOT / "research" / "results")
    parser.add_argument("--summary", action="store_true", help="свести уже сохранённые результаты")
    parser.add_argument("--worker", action="store_true", help=argparse.SUPPRESS)
    parser.add_argument("--extra", action="store_true", help=argparse.SUPPRESS)
    parser.add_argument("--disable-coloring", action="store_true", help=argparse.SUPPRESS)
    parser.add_argument("--verify-coloring", action="store_true", help="проверить всю серию при NW≤4096")
    args = parser.parse_args()
    if args.worker:
        worker(args.extra, args.disable_coloring)
        return
    if args.verify_coloring:
        verify_coloring()
        return
    if args.summary:
        summarize(args.out)
        return
    with tempfile.TemporaryDirectory() as tmp:
        base = Path(tmp)
        data = subprocess.check_output(["git", "archive", BASE], cwd=ROOT)
        subprocess.run(["tar", "-xf", "-"], cwd=base, input=data, check=True)
        (base / ".venv").symlink_to(sys.prefix, target_is_directory=True)
        subprocess.run(
            ["cmake", "-S", ".", "-B", "build", "-DCMAKE_BUILD_TYPE=Release"], cwd=base, check=True
        )
        subprocess.run(["cmake", "--build", "build", "--parallel", "2"], cwd=base, check=True)
        compare(base, args.out)


if __name__ == "__main__":
    main()
