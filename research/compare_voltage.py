"""Парный контроль изменения cpp/voltage.hpp относительно GRE 8830210.

Запуск из GRE-research: .venv/bin/python -B research/compare_voltage.py > /tmp/voltage.json
Обе программы собираются во временном каталоге с одинаковыми заголовками базовой версии,
кроме проверяемого файла. Время охватывает только вызов voltage, включая обход инволюций.
Лимит одинаков и включает все старты. Неуспех при данном лимите означает UNKNOWN.
Основная серия из 13 сочетаний (N,K,W,target) проверяет крайние случаи при L=2.
Для более широкой выборки запустите с --broad. По умолчанию это 128 других сочетаний
при 10 000 оценок и четырёх seed для каждого. Сравнивать следует версии внутри серии.
"""

import argparse
import hashlib
import json
import os
import platform
import subprocess
import sys
import tempfile
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))
from engine import verify  # noqa: E402

BASE = "88302109d3587f747b4c36a63ce5c970946b77c0"
CASES = (
    (8, 4, 3, 2),
    (10, 5, 3, 2),
    (12, 4, 6, 3),
    (12, 5, 7, 3),
    (14, 4, 6, 3),
    (14, 5, 6, 3),
    (16, 5, 6, 3),
    (16, 6, 6, 3),
    (20, 3, 3, 3),
    (13, 6, 7, 3),
    (15, 6, 7, 3),
    (22, 5, 4, 3),
    (16, 4, 8, 2),  # Отрицательный контроль. NW=128 > 1+(K+2)^2.
)
HEADERS = ("cubic_start.hpp", "search_graph.hpp", "search_start.hpp", "voltage.hpp")
FLAGS = ("-std=c++20", "-O3")
DRIVER = r"""
#include "voltage.hpp"
#include <chrono>
#include <iostream>

using namespace gre::search;
void print(const Edges& edges) {
    std::cout << ",[";
    bool first = true;
    for (auto [u, v] : edges) {
        if (!first)
            std::cout << ",";
        std::cout << "[" << u << "," << v << "]";
        first = false;
    }
    std::cout << "]";
}

int main() {
    int n, k, w, target, steps;
    Word seed;
    while (std::cin >> n >> k >> w >> target >> steps >> seed) {
        Random start{0};
        const auto h = construct_chords({n, k, 1, 0, 0, 0}, start, false);
        const auto begin = std::chrono::steady_clock::now();
        const auto e = voltage(n, k, w, h, target, steps, seed);
        const auto elapsed = std::chrono::steady_clock::now() - begin;
        std::cout << "[" << std::chrono::duration_cast<std::chrono::nanoseconds>(elapsed).count();
        print(h);
        print(e);
        std::cout << "]" << std::endl;
    }
}
"""


def compile_pair(directory, compiler):
    """Фиксирует зависимости, опции и хеши реально скомпилированных заголовков."""
    hashes = {}
    for header in HEADERS:
        data = subprocess.check_output(["git", "show", f"{BASE}:cpp/{header}"], cwd=ROOT)
        (directory / header).write_bytes(data)
        hashes[header] = hashlib.sha256(data).hexdigest()
    (directory / "driver.cpp").write_text(DRIVER)
    for name in ("base", "candidate"):
        if name == "candidate":
            data = (ROOT / "cpp/voltage.hpp").read_bytes()
            (directory / "voltage.hpp").write_bytes(data)
            hashes["candidate/voltage.hpp"] = hashlib.sha256(data).hexdigest()
        subprocess.run([compiler, *FLAGS, "driver.cpp", "-o", name], cwd=directory, check=True)
    return hashes


def check(case, h, edges):
    """Проверяет все расстояния на полном графе и инвариантность внешних рёбер."""
    if not edges:
        return None
    n, k, w, target = case
    measured = verify.check(n, k, w, 2, h, edges)
    if measured["diameter"] > target:
        raise ValueError("Нарушена цель поиска")
    rotated = {tuple(sorted(((u + n) % (n * w), (v + n) % (n * w)))) for u, v in edges}
    if rotated != {tuple(sorted(edge)) for edge in edges}:
        raise ValueError("Нарушена симметрия C_W")
    return measured["diameter"]


def run(process, case, steps, seed, repeat):
    """Повторяется первый запуск для каждого основания, опционально все запуски."""
    line = " ".join(map(str, (*case, steps, seed))) + "\n"

    def once():
        process.stdin.write(line)
        process.stdin.flush()
        return json.loads(process.stdout.readline())

    elapsed, h, edges = once()
    if repeat and once()[1:] != [h, edges]:
        raise ValueError("Повторный запуск изменил ответ")
    d = check(case, h, edges)
    return h, dict(ns=elapsed, diameter=d, external=edges)


def seeds(samples):
    """Новая серия без малых целых seed, на которых подбирались эвристики."""
    for i in range(samples):
        digest = hashlib.sha256(f"GRE-voltage-control-v1/{i}".encode()).digest()
        yield int.from_bytes(digest[:8], "big")


def broad_cases():
    """128 других сочетаний. Для D=2 отсекаются превышения ёмкости 2+2K+2K+2."""
    pool = [
        (n, k, w, target)
        for n in range(6, 31)
        for k in range(3, min(n, 9))
        if n * k % 2 == 0
        for w in range(3, 10)
        if n * w <= 128
        for target in (2, 3)
        if (target == 3 or n * (w - 1) <= 4 * k + 4) and (n, k, w, target) not in CASES
    ]
    return sorted(pool, key=lambda p: hashlib.sha256(f"GRE-voltage-broad-v1/{p}".encode()).digest())[:128]


def compare(directory, steps, samples, repeat, cases=CASES):
    """Чередует порядок запусков, все сравнения используют общее H и одинаковые seed."""
    report = []
    with (
        subprocess.Popen(
            [directory / "base"], stdin=subprocess.PIPE, stdout=subprocess.PIPE, text=True
        ) as base,
        subprocess.Popen(
            [directory / "candidate"], stdin=subprocess.PIPE, stdout=subprocess.PIPE, text=True
        ) as candidate,
    ):
        for case in cases:
            rows = []
            fixture = None
            for i, seed in enumerate(seeds(samples)):
                row = {"seed": seed}
                programs = [("base", base), ("candidate", candidate)]
                if i % 2:
                    programs.reverse()
                for name, process in programs:
                    h, row[name] = run(process, case, steps, seed, repeat or i == 0)
                    if fixture is None:
                        fixture = h
                        verify.check(case[0], case[1], 1, 0, h)
                    if fixture != h:
                        raise ValueError("Сравниваемые основания различаются")
                rows.append(row)
            result = dict(case=case, chords=fixture, pairs=rows)
            for name in ("base", "candidate"):
                result[name] = dict(
                    found=sum(r[name]["diameter"] is not None for r in rows),
                    total_ns=sum(r[name]["ns"] for r in rows),
                )
            report.append(result)
    if base.returncode or candidate.returncode:
        raise RuntimeError("Ошибка выполнения контрольной программы")
    return report


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--steps", type=int)
    parser.add_argument("--samples", type=int)
    parser.add_argument("--broad", action="store_true")
    parser.add_argument("--repeat", action="store_true")
    args = parser.parse_args()
    if args.steps is None:
        args.steps = 10000 if args.broad else 100000
    if args.samples is None:
        args.samples = 4 if args.broad else 16
    if not 0 <= args.steps < 2**31 or args.samples <= 0:
        parser.error("Нужны неотрицательный лимит int32 и положительный размер выборки")
    compiler = os.environ.get("CXX", "c++")
    with tempfile.TemporaryDirectory() as work:
        directory = Path(work)
        hashes = compile_pair(directory, compiler)
        cases = broad_cases() if args.broad else CASES
        data = compare(directory, args.steps, args.samples, args.repeat, cases)
    print(
        json.dumps(
            dict(
                base=BASE,
                headers=hashes,
                platform=platform.platform(),
                compiler=subprocess.check_output([compiler, "--version"], text=True).splitlines()[0],
                flags=FLAGS,
                cases=data,
                **vars(args),
            )
        )
    )


if __name__ == "__main__":
    main()
