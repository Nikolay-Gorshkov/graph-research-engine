"""Сравнение полного перебора базисов и всех минимумов CR с закреплёнными ревизиями."""

import argparse
import random
import subprocess
from pathlib import Path
from statistics import median
from time import perf_counter_ns
from types import ModuleType

if __package__:
    from . import ring_gap
else:
    import ring_gap


REFERENCE = "88302109d3587f747b4c36a63ce5c970946b77c0"
BASELINES = {
    "8830210": REFERENCE,
    "15a96db": "15a96db0d342d5ef4089adf8e3c3457c0452eb5a",
}


def _reference(baseline: str = "8830210") -> ModuleType:
    """Загружает зафиксированную ревизию, не меняя файлы в рабочей копии."""
    path = f"{BASELINES[baseline]}:research/ring_gap.py"
    source = subprocess.check_output(
        ["git", "--no-replace-objects", "show", path], cwd=Path(__file__).resolve().parents[1]
    )
    module = ModuleType("ring_gap_reference")
    module.__file__ = path
    module.__package__ = __package__
    exec(compile(source, path, "exec"), module.__dict__)
    return module


def _compare_bases(old: ModuleType) -> int:
    """Сравнивает все базисы вместе с кратностями на нескольких порогах для каждого порядка."""
    rng = random.Random(55019)
    sample = [rng.randrange(5000, 10**8) for _ in range(500)]
    count = 0
    for m in (*range(3, 3500), *sample):
        bound = old.lower_bound(2 * m)
        for d in range(max(2, bound - 1), bound + 4):
            expected = sorted(old._bases(m, d))
            actual = sorted(ring_gap._bases(m, d))
            if expected != actual:
                raise AssertionError(f"Разные наборы базисов при m={m}, d={d}")
            count += 1
    return count


def _compare_minima(old: ModuleType, n: int, repeat: int):
    """Чередует порядок запусков. Время сверки списков и вывода в замер не входит."""
    versions = old, ring_gap
    times = ([], [])
    expected = None
    for run in range(repeat):
        for index in (run % 2, 1 - run % 2):
            start = perf_counter_ns()
            result = versions[index].all_minima(n)
            times[index].append((perf_counter_ns() - start) / 10**6)
            if expected is None:
                expected = result
            elif expected != result:
                raise AssertionError(f"Разные диаметры или оптимальные шаги при N={n}")
    diameter, steps = expected
    return diameter, len(steps), median(times[0]), median(times[1])


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--baseline", choices=BASELINES, default="8830210", help="ревизия для сравнения")
    parser.add_argument("orders", type=int, nargs="*", default=[10**k for k in range(8, 13)])
    parser.add_argument("--repeat", type=int, default=3, help="сколько раз запускать каждую версию")
    args = parser.parse_args()
    if args.repeat < 1 or any(n < 6 or n % 2 for n in args.orders):
        parser.error("Нужны положительное число повторов и чётные N ≥ 6")
    old = _reference(args.baseline)
    print(f"Совпали все базисы на {_compare_bases(old)} парах (m,d). Повторов на порядок: {args.repeat}")
    print(f"N D шагов {args.baseline}_мс текущая_мс ускорение")
    for n in args.orders:
        diameter, count, before, after = _compare_minima(old, n, args.repeat)
        print(f"{n} {diameter} {count} {before:.4f} {after:.4f} {before / after:.2f}x")


if __name__ == "__main__":
    main()
