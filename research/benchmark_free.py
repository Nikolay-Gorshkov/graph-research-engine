"""Сравнение свободных минимумов на одних входах в отдельных процессах Python."""

import argparse
import csv
import json
import os
import subprocess
import sys
from pathlib import Path
from statistics import median
from time import perf_counter_ns

ROOT = Path(__file__).resolve().parents[1]
STAGES = ("wheel", "cylinder", "block")


def tables():
    groups = {name: [] for name in STAGES}
    for path, fields, column in (
        ("inputs/atlas.csv", "nkwl", "D"),
        ("results/blocks.csv", "nkwlcm", "D3"),
    ):
        with (ROOT / "research" / path).open(encoding="utf-8", newline="") as src:
            for row in csv.DictReader(src):
                args = [int(row[k]) for k in fields]
                if args[2:] == [1, 0]:
                    args = args[:2]
                groups[STAGES[len(args) // 2 - 1]].append((args, int(row[column])))
    return groups


def worker():
    # Каждый запуск начинается с пустыми кэшами доказательств. В замер
    # не входят импорт модулей верхнего уровня, ввод и сверка результатов.
    sys.path.insert(0, os.getcwd())
    from engine import free_minimum as fm

    if Path(fm.__file__).resolve().parents[1] != Path.cwd():
        raise RuntimeError(f"Загружен посторонний модуль {fm.__file__}")
    inputs, edges, seconds = json.load(sys.stdin)
    specs = [fm.Spec(*values) for values in inputs]
    answers = []
    start = perf_counter_ns()
    for spec in specs:
        result = fm.minimize(spec, seconds=seconds, edges=edges)
        answers.append(
            (
                result["proved"],
                result["lb"],
                result["minimum"],
                result["ub"],
                result.get("witness_diameter"),
            )
        )
        del result
    elapsed = perf_counter_ns() - start
    json.dump([elapsed, answers], sys.stdout)


def invoke(root, values, edges, seconds):
    completed = subprocess.run(
        [sys.executable, "-B", str(Path(__file__).resolve()), "--worker"],
        cwd=root,
        input=json.dumps([values, edges, seconds]),
        env={**os.environ, "PYTHONHASHSEED": "0"},
        text=True,
        capture_output=True,
    )
    if completed.returncode:
        raise RuntimeError(completed.stderr)
    return json.loads(completed.stdout)


def grid():
    """Все допустимые задачи до 256, 96 и 64 вершин на трёх этапах."""
    wheels, cylinders, blocks = [], [], []
    for n in range(4, 257):
        for k in range(3, n):
            if n * k % 2:
                continue
            wheels.append((n, k))
            for w in range(2, 96 // n + 1):
                span = n * w
                for l in range(1, n * (w - 1) + 1):
                    if span * l % 2:
                        continue
                    cylinders.append((n, k, w, l))
                    for c in range(2, 64 // span + 1):
                        for m in range(1, span * (c - 1) + 1):
                            if not span * c * m % 2:
                                blocks.append((n, k, w, l, c, m))
    return wheels, cylinders, blocks


def coverage(base):
    for stage, params in zip(STAGES, grid(), strict=True):
        old_time, old = invoke(base, params, False, 0)
        new_time, new = invoke(ROOT, params, False, 0)
        for p, a, b in zip(params, old, new, strict=True):
            if not a[1] <= b[1] <= b[3] <= a[3] or (a[0] and a[2] != b[2]):
                raise RuntimeError(f"Границы ухудшились или противоречат друг другу, {p} {a} {b}")
        print(
            json.dumps(
                dict(
                    stage=stage,
                    cases=len(params),
                    baseline=sum(x[0] for x in old),
                    current=sum(x[0] for x in new),
                    baseline_ms=old_time / 1e6,
                    current_ms=new_time / 1e6,
                )
            ),
            flush=True,
        )


def thresholds(base, args):
    """Повторный прогон без предположения, что предыдущая версия решала всё."""
    data = ROOT / "research" / "inputs" / "threshold53.jsonl"
    rows = [json.loads(row) for row in data.read_text().splitlines()]
    values = [row["params"] for row in rows]
    samples = {base: [], ROOT: []}
    for rep in range(args.repeats):
        run_answers = {}
        for root in (ROOT, base) if rep % 2 else (base, ROOT):
            elapsed, answers = invoke(root, values, args.edges, args.seconds)
            samples[root].append(
                dict(
                    ms=elapsed / 1e6,
                    proved=sum(x[0] for x in answers),
                    witnesses=sum(x[0] and x[4] == x[2] for x in answers),
                    feasible=sum(x[3] <= r["threshold"] for x, r in zip(answers, rows, strict=True)),
                    impossible=sum(x[1] > r["threshold"] for x, r in zip(answers, rows, strict=True)),
                )
            )
            run_answers[root] = answers
        for p, a, b in zip(values, run_answers[base], run_answers[ROOT], strict=True):
            if max(a[1], b[1]) > min(a[3], b[3]):
                raise RuntimeError(f"Несовместимые ответы {p} {a} {b}")
    print(
        json.dumps(
            dict(
                cases=len(rows),
                seconds=args.seconds,
                edges=args.edges,
                baseline=samples[base],
                current=samples[ROOT],
            )
        )
    )


def run(root, rows, edges, seconds):
    elapsed, answers = invoke(root, [params for params, _ in rows], edges, seconds)
    for (params, d), answer in zip(rows, answers, strict=True):
        expected = [True, d, d, d, d if edges else None]
        if answer != expected:
            raise RuntimeError(f"{root} {params} ожидалось {expected}, получено {answer}")
    return elapsed / 1e6


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--baseline", type=Path, required=True, help="Каталог собранной предыдущей версии")
    parser.add_argument("--repeats", type=int, default=5)
    parser.add_argument("--seconds", type=float, default=5.0, help="Лимит на одну задачу")
    parser.add_argument("--edges", action="store_true", help="Запрашивать ещё и все рёбра")
    mode = parser.add_mutually_exclusive_group()
    mode.add_argument("--grid", action="store_true", help="Проверить границы без перебора")
    mode.add_argument("--thresholds", action="store_true", help="Повторить 53 пороговые задачи")
    args = parser.parse_args()
    base = args.baseline.resolve()
    if args.repeats < 1 or args.seconds <= 0 or base == ROOT:
        parser.error("Нужны разные версии, положительные число повторов и лимит времени")
    if args.grid:
        return coverage(base)
    if args.thresholds:
        return thresholds(base, args)
    for stage, rows in tables().items():
        samples = {base: [], ROOT: []}
        for rep in range(args.repeats):
            for root in (ROOT, base) if rep % 2 else (base, ROOT):
                samples[root].append(run(root, rows, args.edges, args.seconds))
        before, after = median(samples[base]), median(samples[ROOT])
        print(
            json.dumps(
                dict(
                    stage=stage,
                    cases=len(rows),
                    edges=args.edges,
                    baseline_ms=samples[base],
                    current_ms=samples[ROOT],
                    median_speedup=before / after,
                )
            ),
            flush=True,
        )


if __name__ == "__main__":
    if sys.argv[1:] == ["--worker"]:
        worker()
    else:
        main()
