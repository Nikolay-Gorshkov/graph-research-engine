"""Парная проверка на 256 входах вне задач разработки.

Запуск после сборки GRE командой .venv/bin/python -B research/benchmark_sample.py
из рабочей ветки. Размеры выборки и правило упорядочивания заданы до сравнения.
Данные одного входа не используются в другом. Время в таблицу не входит.
"""

import argparse
import csv
import hashlib
import json
import subprocess
import sys
import tempfile
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
from benchmark_layers import BASE, ROOT, measure, trials

RESULTS = ROOT / "research" / "results"


def sample():
    """Выбирает первые 256 различных параметров по воспроизводимому порядку."""
    excluded = {(n, k, w, l) for _, n, k, w, l, *_ in trials()} | {
        (2 * k + 2, k, 3, 2) for k in range(3, 15)
    }
    pool = [
        (n, k, w, l)
        for n in range(6, 25)
        for k in range(3, n - 1)
        if n * k % 2 == 0
        for w in range(3, 8)
        if n * w <= 128
        for l in range(1, 2 * w + 1)
        if not n * w * l % 2 and (n, k, w, l) not in excluded
    ]
    return sorted(pool, key=lambda p: hashlib.sha256(f"GRE-test-v1/{p}".encode()).digest())[:256]


def worker(repo):
    """Фиксирует хеш исходников и проверяет каждую задачу с новым реестром."""
    sys.path.insert(0, str(repo))
    from engine import _native, archive

    for module in (archive, _native):
        if Path(module.__file__).resolve().parents[1] != repo:
            raise ValueError("Подменён каталог сборки")
    digest = hashlib.sha256()
    for f in sorted((*repo.glob("cpp/*.cpp"), *repo.glob("cpp/*.hpp"))) + sorted(repo.glob("engine/*.py")):
        digest.update(f.name.encode() + b"\0" + f.read_bytes())
    rows = []
    for case in sample():
        with tempfile.TemporaryDirectory() as tmp, archive.writer(tmp) as db:
            row = measure(db, None, "sample", *case, (), 0)
            rows.append(
                [
                    list(case),
                    row["proved"],
                    row["final_proved"],
                    row["steps"],
                    row["final_ub"],
                    row["lb"],
                    row["provisional"],
                ]
            )
    print(json.dumps({"sources": digest.hexdigest(), "rows": rows}))


def compare(base, dest):
    """Исключает смешивание версий и проверяет совместимость границ."""
    builds = json.loads((RESULTS / "benchmark_layers.json").read_text())["builds"]
    data = {}
    for version, repo in [("base", base), ("branch", ROOT)]:
        cmd = [sys.executable, "-IB", str(Path(__file__).resolve()), "--worker", str(repo)]
        run = json.loads(subprocess.check_output(cmd))
        if run["sources"] != builds[version]["sources"]:
            raise ValueError("Нужны те же исходники, что в benchmark_layers.json")
        data[version] = run["rows"]
        print(version, len(run["rows"]), *(sum(r[i] for r in run["rows"]) for i in [1, 2, 3]))
    for left, right in zip(data["base"], data["branch"], strict=True):
        if left[0] != right[0]:
            raise ValueError("Наборы параметров не совпали")
        if not (left[6] or right[6]) and max(left[5], right[5]) > min(left[4], right[4]):
            raise ValueError("Проверенные интервалы не пересекаются")
    with dest.open("w", newline="") as file:
        writer = csv.writer(file, lineterminator="\n")
        writer.writerow(
            [
                "version",
                "n",
                "k",
                "w",
                "l",
                "proved",
                "final_proved",
                "steps",
                "final_ub",
                "lb",
                "provisional",
            ]
        )
        for version, rows in data.items():
            writer.writerows((version, *case, *values) for case, *values in rows)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--out", type=Path, default=RESULTS / "benchmark_sample.csv")
    parser.add_argument("--base", type=Path, help="Готовая сборка базового коммита")
    parser.add_argument("--worker", type=Path, help=argparse.SUPPRESS)
    args = parser.parse_args()
    if args.worker:
        worker(args.worker.resolve())
    elif args.base:
        compare(args.base.resolve(), args.out)
    else:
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
