"""Полная сетка свободной задачи, парные замеры и проверка построений.

.venv/bin/python -B research/benchmark_v13.py --candidate HEAD --out scratch/repeat-v13

Используются две чистые сборки Release. В каждом новом процессе сначала создаём
все Spec, затем для трёх этапов измеряем minimize(seconds=0, edges=False) с
извлечением границ. Ленивые импорты и кэши внутри серии допустимы одинаково
для обеих версий. Сверка сертификатов, печать и сборка вне измерения.
"""

import argparse
import csv
import gzip
import io
import json
import os
import platform
import shutil
import subprocess
import sys
import tempfile
from collections import Counter
from pathlib import Path
from statistics import median
from time import perf_counter_ns

from benchmark_free import STAGES, grid
from compare_speed import build, digest

SCRIPT = Path(__file__).resolve()
VERSIONS = ("baseline", "candidate")


def measure(fm):
    groups = [[fm.Spec(*p) for p in group] for group in grid()]
    times, answers = [], []
    for group in groups:
        rows = []
        start = perf_counter_ns()
        for p in group:
            result = fm.minimize(p, seconds=0, edges=False)
            rows.append((result["lb"], result["ub"], result["minimum"], result["proved"], result["checks"]))
        times.append(perf_counter_ns() - start)
        for p, (lo, hi, value, proved, checks) in zip(group, rows, strict=True):
            if checks or not 1 <= lo <= hi or proved != (lo == hi) or value != (lo if proved else None):
                raise ValueError(f"{p}: ответ не согласован с интервалом или запускался поиск")
            answers.append([lo, hi])
    return {"ns": times, "bounds": answers}


def verify(fm):
    """Проверить сборку границ и по одному доступному построителю лучшей оценки."""
    import networkx as nx

    from engine import free_witness as fw

    answers, by_stage, methods = [], [], Counter()
    for group in grid():
        count = 0
        for values in group:
            p = fm.Spec(*values)
            limits = fm.bounds(p)
            lo = max(b.lo for b in limits if b.lo is not None)
            hi = min(b.hi for b in limits if b.hi is not None)
            answers.append([lo, hi])
            rule = next((b for b in limits if b.hi == hi and b.builder is not None), None)
            if rule is None:
                continue
            edges = rule.builder(p)
            python = fw._python_diameter(p, edges)
            native = fw._native_diameter(p.n, p.k, p.w, p.l, p.c, p.m, edges)
            reference = nx.diameter(nx.Graph(edges))
            if not hi == python == native == reference:
                raise ValueError(f"{p}: {hi=}, {python=}, {native=}, {reference=}")
            count += 1
            methods[rule.reason] += 1
        by_stage.append(count)
    return dict(bounds=answers, graphs=by_stage, methods=methods, networkx=nx.__version__)


def worker(mode):
    sys.path.insert(0, str(Path.cwd()))
    from engine import free_minimum as fm

    if Path(fm.__file__).resolve().parent != Path.cwd() / "engine":
        raise ValueError("Загружен посторонний модуль")
    if mode == "python_only":
        if fm._complete_layers is not None:
            raise ValueError("В варианте Python обнаружен нативный модуль")
    else:
        from engine import _native

        if Path(_native.__file__).resolve().parent != Path.cwd() / "engine":
            raise ValueError("Загружена посторонняя сборка")
    if mode == "without_direct":
        # Отключаем дополнительные построения (включая варианты с разными основаниями).
        # Все нижние оценки, базовые построения и бюджет оставляем прежними.
        from engine import free_direct

        free_direct.append_bounds = lambda p, limits, lower: None
    if mode == "without_lift":
        # Возвращаем прежние области применения двух семейств паросочетаний.
        from engine import free_many

        original = free_many.diameter
        free_many.diameter = lambda p: original(p) if p.c > 2 else None
        free_many.lift_possible = lambda p: False
    data = verify(fm) if mode == "verify" else measure(fm)
    json.dump(data, sys.stdout, ensure_ascii=False)


def run(repo, mode):
    env = {k: v for k, v in os.environ.items() if not k.startswith("PYTHON")}
    env.update(
        PYTHONHASHSEED="0", OMP_NUM_THREADS="1", OPENBLAS_NUM_THREADS="1", VECLIB_MAXIMUM_THREADS="1"
    )
    return json.loads(
        subprocess.check_output([sys.executable, "-sB", SCRIPT, "--worker", mode], cwd=repo, env=env)
    )


def compare(out, answers):
    stream = io.StringIO(newline="")
    writer = csv.writer(stream, lineterminator="\n")
    writer.writerow(
        [
            "stage",
            "N",
            "K",
            "W",
            "L",
            "C",
            "M",
            "base_lo",
            "base_hi",
            "lo",
            "hi",
            "off_lo",
            "off_hi",
            "no_lift_lo",
            "no_lift_hi",
        ]
    )
    groups = grid()
    params = (p for group in groups for p in group)
    counts = {stage: Counter(cases=len(group)) for stage, group in zip(STAGES, groups, strict=True)}
    for p, base, candidate, off, no_lift in zip(params, *answers, strict=True):
        stage = len(p) // 2
        if not base[0] <= candidate[0] <= candidate[1] <= base[1]:
            raise ValueError(f"{p}: ослабление границ или противоречие, {base}, {candidate}")
        for ablation in (off, no_lift):
            if max(ablation[0], candidate[0]) > min(ablation[1], candidate[1]):
                raise ValueError(f"{p}: несовместимые интервалы при отключении построений")
        exact = candidate[0] == candidate[1]
        previous = base[0] == base[1]
        reduced = off[0] == off[1]
        counts[STAGES[stage - 1]].update(
            baseline=previous,
            candidate=exact,
            gained=exact and not previous,
            open=not exact,
            tighter=candidate != base,
            without_direct=reduced,
            lost_without_direct=exact and not reduced,
            gained_without_direct=reduced and not exact,
            without_lift=no_lift[0] == no_lift[1],
            lost_without_lift=exact and no_lift[0] != no_lift[1],
            gained_without_lift=not exact and no_lift[0] == no_lift[1],
        )
        writer.writerow([stage, *p, *(1, 0, 1, 0)[len(p) - 2 :], *base, *candidate, *off, *no_lift])
    payload = stream.getvalue().encode()
    (out / "grid.csv.gz").write_bytes(gzip.compress(payload, mtime=0))
    total = Counter()
    for values in counts.values():
        total.update(values)
    counts["total"] = total
    return {"cases": counts, "csv_sha256": digest(payload)}


def experiment(args, directory):
    repos = {name: directory / name for name in VERSIONS}
    identities = {name: build(repos[name], getattr(args, name)) for name in VERSIONS}
    samples = {name: [] for name in VERSIONS}
    results = {}
    for trial in range(args.repeats):
        for name in VERSIONS[:: (-1) ** trial]:
            data = run(repos[name], "normal")
            if results.setdefault(name, data["bounds"]) != data["bounds"]:
                raise ValueError(f"{name}: границы между прогонами различаются")
            times = data["ns"]
            samples[name].append([*times, sum(times)])
            print(trial + 1, name, sum(times) / 1e6, "ms", flush=True)
    medians = {
        name: [median(column) for column in zip(*values, strict=True)] for name, values in samples.items()
    }
    off = run(repos["candidate"], "without_direct")["bounds"]
    no_lift = run(repos["candidate"], "without_lift")["bounds"]
    diff = compare(args.out, [results["baseline"], results["candidate"], off, no_lift])
    print(diff["cases"], flush=True)
    checks = run(repos["candidate"], "verify")
    if checks.pop("bounds") != results["candidate"]:
        raise ValueError("Границы из списка обоснований не совпали с результатом minimize")
    plain = directory / "python_only"
    shutil.copytree(
        repos["candidate"] / "engine",
        plain / "engine",
        ignore=shutil.ignore_patterns("*.so", "*.pyd", "__pycache__"),
    )
    python_only = run(plain, "python_only")
    if python_only["bounds"] != results["candidate"]:
        raise ValueError("Различаются интервалы с нативным модулем и без него")
    checks["matching_intervals_python_cpp"] = len(python_only["bounds"])
    cpu = platform.processor()
    if sys.platform == "darwin":
        cpu = subprocess.check_output(["sysctl", "-n", "machdep.cpu.brand_string"], text=True).strip()
    return dict(
        python=platform.python_version(),
        cpu=cpu,
        os=platform.platform(),
        compiler=subprocess.check_output(["c++", "--version"], text=True).splitlines()[0],
        build="CMake Release",
        sources=identities,
        columns=[*STAGES, "total"],
        samples_ns=samples,
        median_ns=medians,
        speedup=medians["baseline"][-1] / medians["candidate"][-1],
        verification=checks,
        **diff,
    )


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--baseline", default="5a8753c")
    parser.add_argument("--candidate", default="HEAD")
    parser.add_argument("--repeats", type=int, default=7)
    parser.add_argument("--out", type=Path, required=True)
    args = parser.parse_args()
    if args.repeats < 1:
        parser.error("Нужен хотя бы один повтор")
    args.out.mkdir(exist_ok=True, parents=True)
    with tempfile.TemporaryDirectory() as tmp:
        report = experiment(args, Path(tmp))
    (args.out / "results.json").write_text(
        json.dumps(report, ensure_ascii=False, indent=2) + "\n", encoding="utf-8"
    )
    print(
        "Коэффициент ускорения",
        report["speedup"],
        "Проверено графов",
        sum(report["verification"]["graphs"]),
    )


if __name__ == "__main__":
    if sys.argv[1:2] == ["--worker"]:
        worker(sys.argv[2])
    else:
        main()
