"""Парное сравнение автоматического старта задачи P в двух версиях GRE.

.venv/bin/python -B research/compare_starts.py --candidate HEAD --out build/starts
Для сравнения с другой исходной версией добавьте --base 8471722.
По умолчанию используется 15a96db.
При незакоммиченных изменениях можно указать --candidate worktree.
Для короткой проверки запуска служит --limit 10.

Проверяем 1251 разную пару (N,K). В выборке пересекаются малые порядки,
сетка вблизи √N, специальные порядки полей и сжатия при K=4. Учитываем
каждую пару один раз. Это целевая выборка, её нельзя считать случайной.
Два отдельных процесса загружают по одной сборке Release. Порядок версий
в каждой паре чередуется, порядок входов перемешивается в каждом раунде.
Время включает один вызов _native.search с получением хорд и состояния.
Обмен с процессом, независимая проверка рёбер и хеширование вне замера.
Отдельно проверяем продолжение сохранений старой версии на 13 входах.
"""

import argparse
import json
import math
import os
import platform
import random
import statistics
import subprocess
import sys
import tempfile
from collections import Counter
from contextlib import contextmanager
from pathlib import Path
from time import perf_counter_ns

if __package__:
    from . import compare_speed as speed
else:
    sys.path.insert(0, str(Path(__file__).resolve().parent))
    import compare_speed as speed

SCRIPT = Path(__file__).resolve()
SEED = 20261229
RESUME = (
    (24, 5),
    (21, 6),
    (31, 6),
    (50, 7),
    (134, 16),
    (32, 4),
    (24, 4),
    (36, 4),
    (41, 4),
    (260, 20),
    (162, 13),
    (163, 14),
    (273, 18),
)


def cases():
    """Пары без повторов с сохранением всех признаков исходной выборки."""
    small = {
        (n, k)
        for n in range(10, 129)
        for k in range(4, min(n - 1, 2 * math.isqrt(n) + 4))
        if n * k % 2 == 0 and n <= k * k + 1
    }
    big = set()
    for n in [*range(142, 4097, 157), 512, 1024, 2048, 4096]:
        for a in (100, 110, 120, 125, 130, 140, 160, 180, 200):
            k = math.ceil(a * math.sqrt(n - 1) / 100)
            big.add((n, k + n * k % 2))
    fields = set()
    for q in range(3, 64):
        if q not in (4, 8, 9, 16, 25, 27, 32, 49) and any(q % p == 0 for p in range(2, math.isqrt(q) + 1)):
            continue
        fields.add((q * q + q + 1, q + 1 + (q % 2 == 0)))
        if 2 * q * q <= 4096:
            fields.add((2 * q * q, q + (2 * ((q + 1) // 4) if q % 2 else q // 2)))
    groups = dict(small=small, big=big, fields=fields, four={(n, 4) for n in range(24, 35)})
    return {
        pair: "+".join(name for name, group in groups.items() if pair in group)
        for pair in sorted(set.union(*groups.values()))
    }


def measure(native, n, k, verify):
    """Фиксирует результат до первого хода и независимо проверяет первый повтор."""
    begin = perf_counter_ns()
    result = native.search(n, k, 1, 0, [], [], 0, 2, 0, SEED)
    elapsed = perf_counter_ns() - begin
    if result["steps"] != 0 or result["external"] or not result["state"]:
        raise ValueError("Нарушен протокол нулевого старта P")
    chords = result["chords"]
    if verify and speed.verify_graph(n, k, 1, 0, chords, ()) != result["diameter"]:
        raise ValueError(f"Ошибка диаметра при {(n, k)}")
    return dict(
        ns=elapsed,
        steps=result["steps"],
        diameter=result["diameter"],
        state=speed.digest(result["state"]),
        graph=speed.digest(json.dumps(chords).encode()),
    )


def continuation(native, n, k, start, saved=""):
    """Базовая версия передаёт контрольную точку после 41 шага второй сборке."""

    def run(steps, state=b""):
        opts = dict(steps=steps, restart=12, method="anneal", start=start)
        out = native.search(n, k, 1, 0, [], [], 0, 0, 0, SEED, state, opts)
        if out["steps"] != steps:
            raise ValueError("Не выполнен бюджет шагов")
        return out["state"]

    state = run(41) if not saved else bytes.fromhex(saved)
    final = run(32, state)
    if not saved and final != run(73):
        raise ValueError("Исходная сборка не воспроизводит собственную траекторию")
    return dict(saved=state.hex(), continued=speed.digest(final), initial=speed.digest(run(0)))


def worker():
    repo = Path.cwd()
    sys.path.insert(0, str(repo))
    from engine import _native

    path = Path(_native.__file__).resolve()
    if path.parent != repo / "engine":
        raise ValueError("Загружена другая сборка")
    print(
        json.dumps(
            dict(
                binary=speed.digest(path.read_bytes()),
                sources=speed.sources(repo),
                driver=speed.digest(SCRIPT.read_bytes()),
                interpreter=sys.executable,
            )
        ),
        flush=True,
    )
    for line in sys.stdin:
        mode, *args = json.loads(line)
        method = measure if mode == "measure" else continuation
        print(json.dumps(method(_native, *args)), flush=True)


@contextmanager
def process(repo, build):
    env = {k: v for k, v in os.environ.items() if not k.startswith("PYTHON")}
    env.update(
        PYTHONHASHSEED="0", OMP_NUM_THREADS="1", OPENBLAS_NUM_THREADS="1", VECLIB_MAXIMUM_THREADS="1"
    )
    with subprocess.Popen(
        [sys.executable, "-sPB", str(SCRIPT), "--worker"],
        cwd=repo,
        env=env,
        stdin=subprocess.PIPE,
        stdout=subprocess.PIPE,
        text=True,
    ) as child:

        def request(*args):
            print(json.dumps(args), file=child.stdin, flush=True)
            return json.loads(child.stdout.readline())

        expected = dict(
            binary=build["binary"],
            sources=build["sources"],
            driver=speed.digest(SCRIPT.read_bytes()),
            interpreter=sys.executable,
        )
        if json.loads(child.stdout.readline()) != expected:
            raise ValueError("Сменились исходники, бинарный модуль или интерпретатор")
        yield request
        child.stdin.close()
        if child.wait():
            raise RuntimeError("Нештатное завершение измерений")


def medians(rows, rounds):
    """Отделяет изменения диаметра от изменений состояния при равных диаметрах."""
    grouped = {}
    for row in rows:
        key = row["n"], row["k"], row["group"]
        grouped.setdefault(key, {"base": [], "candidate": []})[row["version"]].append(row)
    result = []
    for (n, k, group), versions in grouped.items():
        data = dict(n=n, k=k, group=group)
        for name, observations in versions.items():
            if sorted(r["round"] for r in observations) != list(range(1, rounds + 1)):
                raise ValueError("Неполная серия")
            for key in ("diameter", "state", "graph", "steps"):
                if len({r[key] for r in observations}) != 1:
                    raise ValueError(f"Нестабильный результат при {(n, k)}")
                data[f"{name}_{key}"] = observations[0][key]
            data[f"{name}_ns"] = statistics.median(r["ns"] for r in observations)
        data["same_state"] = data["base_state"] == data["candidate_state"]
        result.append(data)
    return result


def compare(workers, sample, rounds, out):
    rows = []
    for rep in range(1, rounds + 1):
        order = list(sample)
        random.Random(SEED + rep).shuffle(order)
        for i, (n, k) in enumerate(order):
            versions = ("base", "candidate") if (rep + i) % 2 else ("candidate", "base")
            for pos, version in enumerate(versions, 1):
                stats = workers[version]("measure", n, k, rep == 1)
                rows.append(
                    dict(n=n, k=k, group=sample[n, k], round=rep, position=pos, version=version, **stats)
                )
        speed.save(out / "raw.csv", rows)
        print(f"Раунд {rep}/{rounds}, проверено пар {len(sample)}", flush=True)
    pairs = medians(rows, rounds)
    speed.save(out / "medians.csv", pairs)
    checkpoints = []
    for n, k in RESUME:
        for start in ("auto", "cyclic", "random"):
            before = workers["base"]("resume", n, k, start)
            after = workers["candidate"]("resume", n, k, start, before["saved"])
            checkpoints.append(
                dict(
                    n=n,
                    k=k,
                    start=start,
                    base=before["continued"],
                    candidate=after["continued"],
                    resumed=before["continued"] == after["continued"],
                    same_initial=before["initial"] == after["initial"],
                )
            )
    speed.save(out / "resume.csv", checkpoints)
    return dict(
        cases=len(pairs),
        transitions=Counter(f"{r['base_diameter']}->{r['candidate_diameter']}" for r in pairs),
        changed_ties=sum(
            not r["same_state"] and r["base_diameter"] == r["candidate_diameter"] for r in pairs
        ),
        regressions=sum(r["base_diameter"] < r["candidate_diameter"] for r in pairs),
        checkpoints=len(checkpoints),
        resume_failures=sum(not r["resumed"] for r in checkpoints),
        explicit_changes=sum(r["start"] != "auto" and not r["same_initial"] for r in checkpoints),
    )


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--out", type=Path, required=True)
    parser.add_argument("--base", default=speed.BASE, help="исходная версия Git, по умолчанию 15a96db")
    parser.add_argument("--candidate", default="HEAD")
    parser.add_argument("--rounds", type=int, default=3)
    parser.add_argument("--limit", type=int)
    args = parser.parse_args()
    if args.rounds < 1 or args.limit is not None and args.limit < 1:
        parser.error("Нужны положительные интервалы")
    sample = cases()
    if args.limit:
        sample = dict(list(sample.items())[: args.limit])
    with tempfile.TemporaryDirectory() as tmp:
        root = Path(tmp).resolve()
        builds = {
            key: speed.build(root / key, ref)
            for key, ref in [("base", args.base), ("candidate", args.candidate)]
        }
        args.out.mkdir(parents=True, exist_ok=True)
        meta = dict(
            builds=builds,
            seed=SEED,
            rounds=args.rounds,
            cases=len(sample),
            driver=speed.digest(SCRIPT.read_bytes()),
            helper=speed.digest(speed.SCRIPT.read_bytes()),
            python=sys.version,
            platform=platform.platform(),
        )
        (args.out / "config.json").write_text(json.dumps(meta, indent=2) + "\n")
        with (
            process(root / "base", builds["base"]) as base,
            process(root / "candidate", builds["candidate"]) as new,
        ):
            summary = compare(dict(base=base, candidate=new), sample, args.rounds, args.out)
        (args.out / "summary.json").write_text(json.dumps(summary, indent=2) + "\n")
        print(json.dumps(summary))
        if any(summary[k] for k in ("regressions", "resume_failures", "explicit_changes")):
            raise SystemExit(1)


if __name__ == "__main__":
    if sys.argv[1:] == ["--worker"]:
        worker()
    else:
        main()
