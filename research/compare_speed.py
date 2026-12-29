"""Парный замер GRE из двух чистых сборок CMake Release.

.venv/bin/python -B research/compare_speed.py --candidate HEAD --out build/speed
.venv/bin/python -B research/compare_speed.py --suite dense --base 8471722 --out build/dense
Для текущих правок есть --candidate worktree. Ключ --case можно повторять.
При W>12 стандартный Grid не допускает старт Q. Входы остаются в construct.
Отдельный --stress измеряет только внутренний API при W=64 вне Grid.
В наборе dense измеряются только полные старты P+Q, включая один внутренний
при W=16. После замера сверяются также байты GRE1, ключи и показатели.
Таймаут ограничивает весь процесс, включая проверки.

Единица сравнения — одна четвёрка N,K,W,L при фиксированном seed. В каждом
раунде для каждого способа запуска версии идут подряд, порядок чередуется.
Каждое наблюдение получено в новом процессе одного интерпретатора. Импорт
модулей, открытие новой SQLite, создание сессии, аудит и контрольный обход
вне замера. construct включает выдачу рёбер, старт P+Q — оба полных пакета
ensure, prepare, work, commit с фиксацией транзакций. Повторов отжига нет.
Отношения медиан только для совпадающих статусов и границ. Таймаут не даёт
оценки минимума или времени работы алгоритма. Результаты относятся к этому
набору входов, повторы нужны для контроля шума измерений.
"""

import argparse
import csv
import hashlib
import json
import os
import platform
import sqlite3
import statistics
import subprocess
import sys
import tempfile
from pathlib import Path
from time import perf_counter_ns, process_time_ns

BASE = "15a96db0d342d5ef4089adf8e3c3457c0452eb5a"
DENSE_BASE = "8471722a78a1f486447e2120170efe10a2db67b0"
CFG = dict(engine="anneal", strategy="proof", batch=64, seed=20261229, steps=1000, joint=False)
CASES = {
    "tiny": (6, 3, 3, 2),
    "voltage": (14, 4, 6, 2),
    "blocks": (16, 6, 5, 1),
    "cubic": (40, 3, 2, 1),
    "unknown": (16, 4, 5, 2),
    "double": (74, 19, 2, 2),
    "parent": (18, 5, 9, 8),
    "shifts": (80, 20, 2, 3),
    "prism": (180, 95, 2, 1),
    "tight": (90, 43, 5, 4),
    "symmetric": (18, 8, 24, 24),
    "odd": (13, 4, 25, 24),
    "sparse": (27, 24, 36, 1),
    "wide": (512, 130, 2, 2),
    "layers": (24, 11, 32, 31),
    "fallback": (60, 14, 20, 21),
    "field": (210, 102, 7, 6),
    "dense": (144, 72, 5, 4),
    "stress": (26, 7, 64, 63),
}
DENSE_CASES = {
    "complete16": (256, 255, 16, 1),
    "matching12": (256, 254, 12, 1),
    "half12": (256, 128, 12, 1),
    "matching8": (128, 126, 8, 2),
    "odd4": (255, 252, 4, 3),
    "matching3": (128, 126, 3, 2),
    "small3": (96, 94, 3, 2),
    "control5": (24, 20, 5, 1),
}
ALL_CASES = CASES | DENSE_CASES
TIMES = (
    "ns",
    "cpu_ns",
    "p_ns",
    "q_ns",
    "p_prepare_ns",
    "p_work_ns",
    "p_commit_ns",
    "q_prepare_ns",
    "q_work_ns",
    "q_commit_ns",
)
QUALITY = ("status", "lb", "ub", "cap", "cap_proved", "p_lb", "p_ub", "p_proved")
SCRIPT = Path(__file__).resolve()


def digest(data):
    return hashlib.sha256(data).hexdigest()


def verify_graph(n, k, w, l, chords, external):
    """Проверяет простоту, степени и диаметр без вызовов GRE и его расширения."""
    rows = [0] * (n * w)

    def edge(x, y):
        if not (0 <= x < n * w and 0 <= y < n * w) or x == y or rows[x] >> y & 1:
            raise ValueError(f"Недопустимое ребро {(x, y)}")
        rows[x] |= 1 << y
        rows[y] |= 1 << x

    for layer in range(w):
        first = layer * n
        for i in range(n):
            edge(first + i, first + (i + 1) % n)
        for u, v in chords:
            if not (0 <= u < n and 0 <= v < n):
                raise ValueError("Хорда вне слоя")
            edge(first + u, first + v)
    if any(row.bit_count() != k for row in rows):
        raise ValueError("Нарушена внутренняя степень")
    for x, y in external:
        if x // n == y // n:
            raise ValueError("Переход не изменил слой")
        edge(x, y)
    if any(row.bit_count() != k + l for row in rows):
        raise ValueError("Нарушена внешняя степень")
    # Все источники одновременно. В каждом столбце бит i означает достижимость из i.
    reached = [1 << x for x in range(n * w)]
    all_seen = (1 << (n * w)) - 1
    diameter = 0
    while not all(col == all_seen for col in reached):
        current = reached.copy()
        for v, neighbors in enumerate(rows):
            while neighbors and current[v] != all_seen:
                bit = neighbors & -neighbors
                current[v] |= reached[bit.bit_length() - 1]
                neighbors -= bit
        if current == reached:
            raise ValueError("Несвязный граф")
        reached = current
        diameter += 1
    return diameter


def status(lb, ub, proved, optimal_base):
    """Различает глобальный минимум, верхнюю и условную верхнюю оценки."""
    if not 1 <= lb <= ub or bool(proved) != (lb == ub and bool(optimal_base)):
        raise ValueError("Несогласованные границы и признак доказательства")
    return "MINIMUM" if proved else "UPPER" if optimal_base else "PROVISIONAL"


def witness(case, h, e, cap, diameter):
    n, k, w, l = case
    if verify_graph(n, k, 1, 0, h, ()) != cap or verify_graph(n, k, w, l, h, e) != diameter:
        raise ValueError("Неверно указана длина диаметра")
    return digest(json.dumps([h, e], separators=(",", ":")).encode())


def direct(case, solver):
    cpu = process_time_ns()
    wall = perf_counter_ns()
    record = solver.construct(*case, include_edges=True)
    stats = dict(ns=perf_counter_ns() - wall, cpu_ns=process_time_ns() - cpu)
    print("check", flush=True)
    if tuple(record[x] for x in "nkwl") != case:
        raise ValueError("Изменились параметры построения")
    if record["status"] == "unknown":
        if record["proved"] or any(x in record for x in ("diameter", "chords", "external")):
            raise ValueError("UNKNOWN с результатом")
        return dict(stats, status="UNKNOWN")
    if record["status"] != "verified":
        raise ValueError("Неизвестный ответ конструктора")
    cap, base = record["base_diameter"], bool(record["base_proved"])
    lb, ub = record["lower_bound"], record["diameter"]
    return dict(
        stats,
        cap=cap,
        cap_proved=base,
        lb=lb,
        ub=ub,
        status=status(lb, ub, record["proved"], base),
        graph=witness(case, record["chords"], record["external"], cap, ub),
    )


def start(case, solver, archive, audit, directory, *, records=False):
    n, k, w, l = case

    def packet(db, layers, degree, parent=None):
        begin = perf_counter_ns()
        with db:
            task = archive.ensure(db, 1, n, k, layers, degree, parent=parent)
            job = solver.prepare(db, 1, task, CFG.copy(), 0)
            ready = perf_counter_ns()
            out = solver.work(job)
            worked = perf_counter_ns()
            solver.commit(db, 1, job, out)
            task = archive.task(db, task["id"])
        end = perf_counter_ns()
        if job["key"] != "construct" or not out["results"]:
            raise ValueError("Изменился тип стартового пакета")
        return task, out["results"], job["seed"], (end - begin, ready - begin, worked - ready, end - worked)

    with archive.writer(directory) as db:
        with db:
            db.execute("INSERT INTO sessions(id,started,status) VALUES(1,'speed','running')")
        cpu = process_time_ns()
        wall = perf_counter_ns()
        p, initial, p_seed, pt = packet(db, 1, 0)
        q, results, q_seed, qt = packet(db, w, l, p["id"])
        stats = dict(ns=perf_counter_ns() - wall, cpu_ns=process_time_ns() - cpu)
        print("check", flush=True)
        final_p = archive.task(db, p["id"])
        audit.audit(db)
        if records:
            data = [
                [tuple(row) for row in db.execute(query)]
                for query in (
                    "SELECT hex(h),d,hex(checksum),hex(key) FROM wheels ORDER BY id",
                    "SELECT hex(e),d,hex(checksum),hex(key),stats FROM graphs ORDER BY id",
                )
            ]
            stats["records"] = digest(json.dumps(data, separators=(",", ":")).encode())
    # Q иногда регистрирует лучшее основание. Исходный P сохраняем отдельно.
    status(p["lb"], p["ub"], p["proved"], True)
    status(final_p["lb"], final_p["ub"], final_p["proved"], True)
    if bool(q["provisional"]) == bool(final_p["proved"]):
        raise ValueError("Условность Q не согласована с P")
    if min(row[2] for row in initial) != p["ub"] or min(row[2] for row in results) != q["ub"]:
        raise ValueError("Верхняя граница не подтверждена стартовым графом")
    for h, e, diameter, _ in initial:
        if verify_graph(n, k, 1, 0, h, e) != diameter:
            raise ValueError("Ошибочное основание")
    graphs = [witness(case, h, e, final_p["ub"], d) for h, e, d, _ in results]
    return dict(
        stats,
        p_ns=pt[0],
        q_ns=qt[0],
        p_prepare_ns=pt[1],
        p_work_ns=pt[2],
        p_commit_ns=pt[3],
        q_prepare_ns=qt[1],
        q_work_ns=qt[2],
        q_commit_ns=qt[3],
        p_graph=digest(json.dumps([row[0] for row in initial]).encode()),
        p_seed=p_seed,
        q_seed=q_seed,
        p_lb=p["lb"],
        p_ub=p["ub"],
        p_proved=bool(p["proved"]),
        cap=final_p["ub"],
        cap_proved=bool(final_p["proved"]),
        lb=q["lb"],
        ub=q["ub"],
        status=status(q["lb"], q["ub"], q["proved"], final_p["proved"]),
        graph="+".join(graphs),
    )


def sources(repo):
    result = hashlib.sha256()
    files = [repo / "CMakeLists.txt", *repo.glob("engine/*.py"), *repo.glob("cpp/*")]
    for path in sorted(p for p in files if p.is_file()):
        result.update(str(path.relative_to(repo)).encode() + b"\0" + path.read_bytes())
    return result.hexdigest()


def worker(args):
    repo = Path.cwd()
    sys.path.insert(0, str(repo))
    from engine import _native, archive, audit, planner, solver

    native = Path(_native.__file__).resolve()
    for module in (archive, audit, planner, solver, _native):
        if Path(module.__file__).resolve().parent != repo / "engine":
            raise ValueError("Разные каталоги сборки")
    if args["interpreter"] != sys.executable or args["driver"] != digest(SCRIPT.read_bytes()):
        raise ValueError("Сменился интерпретатор или протокол")
    if args["sources"] != sources(repo) or args["binary"] != digest(native.read_bytes()):
        raise ValueError("Сменились исходники или бинарный модуль")
    case, mode = tuple(args["case"]), args["mode"]
    if mode == "start":
        planner.validate_config(dict(CFG, stage="both", **dict(zip("nkwl", map(str, case), strict=True))))
    elif mode == "internal" and case not in (CASES["stress"], DENSE_CASES["complete16"]):
        raise ValueError("Недопустимый вход стресс-теста")
    print("ready", flush=True)
    if mode == "construct":
        row = direct(case, solver)
    else:
        row = start(case, solver, archive, audit, args["directory"], records=case in DENSE_CASES.values())
    print(json.dumps(row))


def build(repo, ref):
    sys.path.insert(0, str(SCRIPT.parent))
    from compare_next import snapshot

    commit = snapshot(repo, ref)
    (repo / ".venv").symlink_to(sys.prefix, target_is_directory=True)
    for command in [
        ["cmake", "-S", ".", "-B", "build", "-DCMAKE_BUILD_TYPE=Release"],
        ["cmake", "--build", "build", "--parallel", "2"],
    ]:
        subprocess.run(command, cwd=repo, check=True, stdout=sys.stderr)
    (native,) = (repo / "engine").glob("_native*.*")
    return dict(revision=commit, sources=sources(repo), binary=digest(native.read_bytes()))


def trial(repo, identity, name, mode, timeout):
    env = {k: v for k, v in os.environ.items() if not k.startswith("PYTHON")}
    env.update(
        PYTHONHASHSEED="0", OMP_NUM_THREADS="1", OPENBLAS_NUM_THREADS="1", VECLIB_MAXIMUM_THREADS="1"
    )
    with tempfile.TemporaryDirectory() as tmp:
        args = dict(identity, case=ALL_CASES[name], mode=mode, directory=tmp)
        try:
            run = subprocess.run(
                [sys.executable, "-sPB", str(SCRIPT), "--worker"],
                cwd=repo,
                env=env,
                input=json.dumps(args).encode(),
                stdout=subprocess.PIPE,
                timeout=timeout,
                check=True,
            )
        except subprocess.TimeoutExpired as exc:
            events = (exc.stdout or b"").splitlines()
            if events != [b"ready"]:
                raise RuntimeError(f"Таймаут вне измеряемого кода {name}, {mode}") from exc
            return dict(status="TIMEOUT")
    ready, check, data = run.stdout.splitlines()
    if ready != b"ready" or check != b"check":
        raise ValueError("Не завершилась независимая проверка")
    return json.loads(data)


def schedule(names, rounds, stress=False):
    """Каждая пара исполняется подряд. При чётном числе повторов порядок сбалансирован."""
    for rep in range(1, rounds + 1):
        for index, name in enumerate(names):
            if name in DENSE_CASES:
                modes = ("start",) if DENSE_CASES[name][2] <= 12 else ("internal",)
            else:
                modes = ("construct", "start") if CASES[name][2] <= 12 else ("construct",)
            for i, mode in enumerate(("internal",) if stress else modes):
                order = ("base", "candidate") if (rep + index + i) % 2 else ("candidate", "base")
                for pos, version in enumerate(order):
                    yield name, mode, rep, pos + 1, version


def stable(rows):
    """Проверяет, что повторы одной версии различаются только временем и порядком."""
    first = rows[0]
    for row in rows:
        if row["status"] == "TIMEOUT":
            return {"status": "TIMEOUT"}
        fields = (*QUALITY, "p_seed", "q_seed", "p_graph", "graph", "records")
        if any(row.get(k) != first.get(k) for k in fields):
            raise ValueError("Сменился результат между повторами одной сборки")
    return first


def summarize(rows):
    summary = []
    for name, mode in dict.fromkeys((r["name"], r["mode"]) for r in rows):
        case = [r for r in rows if (r["name"], r["mode"]) == (name, mode)]
        samples = [[r for r in case if r["version"] == v] for v in ("base", "candidate")]
        if not samples[0] or len(samples[0]) != len(samples[1]):
            raise ValueError("Неполные пары замеров")
        a, b = [stable(group) for group in samples]
        result = dict(name=name, mode=mode, **dict(zip("nkwl", ALL_CASES[name], strict=True)))
        for key, sample, first in zip(("base", "candidate"), samples, (a, b), strict=True):
            result[key] = first["status"]
            for field in QUALITY[1:]:
                result[key + "_" + field] = first.get(field)
            result[key + "_timeouts"] = sum(row["status"] == "TIMEOUT" for row in sample)
            for field in TIMES:
                if field in first:
                    values = [r[field] for r in sample]
                    median = statistics.median(values)
                    result[key + "_" + field] = median
                    if field == "ns":
                        result[key + "_mad_ns"] = statistics.median(abs(v - median) for v in values)
        if "TIMEOUT" not in (a["status"], b["status"]):
            if (a.get("p_seed"), a.get("q_seed")) != (b.get("p_seed"), b.get("q_seed")):
                raise ValueError("Сменились начальные значения")
            if all(x["status"] in ("MINIMUM", "UPPER") for x in (a, b)):
                if a["cap"] != b["cap"] or max(a["lb"], b["lb"]) > min(a["ub"], b["ub"]):
                    raise ValueError(f"Несовместимые подтверждённые границы {name}")
            if all(x.get("p_ub") is not None for x in (a, b)):
                if max(a["p_lb"], b["p_lb"]) > min(a["p_ub"], b["p_ub"]):
                    raise ValueError(f"Несовместимые старты P на {name}")
            if a["status"] != "UNKNOWN" and all(a.get(k) == b.get(k) for k in QUALITY):
                result["ratio"] = result["base_ns"] / result["candidate_ns"]
                if mode != "construct":
                    result["p_ratio"] = result["base_p_ns"] / result["candidate_p_ns"]
                    result["q_ratio"] = result["base_q_ns"] / result["candidate_q_ns"]
                result["same_graph"] = a["graph"] == b["graph"] and a.get("p_graph") == b.get("p_graph")
                if "records" in a and "records" in b:
                    result["same_records"] = a["records"] == b["records"]
        summary.append(result)
    return summary


def save(path, rows):
    fields = list(dict.fromkeys(k for row in rows for k in row))
    with path.open("w", newline="") as out:
        writer = csv.DictWriter(out, fields, lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--out", type=Path, required=True)
    parser.add_argument("--suite", choices=["default", "dense"], default="default")
    parser.add_argument("--base", help="Ревизия Git, по умолчанию 15a96db или 8471722 для dense")
    parser.add_argument("--candidate", default="HEAD")
    parser.add_argument("--case", action="append", choices=ALL_CASES)
    parser.add_argument("--rounds", type=int, default=6)
    parser.add_argument("--stress", action="store_true")
    parser.add_argument("--timeout", type=float, default=10)
    args = parser.parse_args()
    if args.rounds < 1 or args.timeout <= 0 or args.stress and (args.case or args.suite != "default"):
        parser.error("Нужны положительные интервалы и отдельный запуск --stress")
    cases = DENSE_CASES if args.suite == "dense" else CASES
    base = args.base or (DENSE_BASE if args.suite == "dense" else BASE)
    names = ["stress"] if args.stress else list(dict.fromkeys(args.case or cases))
    if not all(name in cases for name in names):
        parser.error("Выбранный --case отсутствует в указанном наборе --suite")
    plan = list(schedule(names, args.rounds, args.stress))
    protocol = dict(interpreter=sys.executable, driver=digest(SCRIPT.read_bytes()))
    with tempfile.TemporaryDirectory() as tmp:
        root = Path(tmp).resolve()
        builds = {
            key: build(root / key, ref) for key, ref in [("base", base), ("candidate", args.candidate)]
        }
        args.out.mkdir(parents=True, exist_ok=True)
        meta = dict(
            protocol,
            python=sys.version,
            sqlite=sqlite3.sqlite_version,
            platform=platform.platform(),
            solver=CFG,
            builds=builds,
            cases={name: cases[name] for name in names},
            rounds=args.rounds,
            timeout=args.timeout,
            stress=args.stress,
        )
        if args.suite != "default":
            meta["suite"] = args.suite
        (args.out / "config.json").write_text(json.dumps(meta, indent=2) + "\n")
        rows = []
        for name, mode, rep, position, version in plan:
            data = trial(root / version, protocol | builds[version], name, mode, args.timeout)
            rows.append(
                dict(
                    name=name,
                    mode=mode,
                    round=rep,
                    position=position,
                    version=version,
                    **dict(zip("nkwl", cases[name], strict=True)),
                    **data,
                )
            )
            print(name, mode, rep, version, data["status"], data.get("ns"), flush=True)
            if position == 2:
                save(args.out / "raw.csv", rows)
        save(args.out / "medians.csv", summarize(rows))


if __name__ == "__main__":
    if sys.argv[1:] == ["--worker"]:
        worker(json.load(sys.stdin))
    else:
        main()
