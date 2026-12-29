"""Воспроизводимое сравнение генераторов точного разрыва CR и Хаара.

    python3 -B research/compare_gap.py --base 15a96db --out /tmp/quick.json
    python3 -B research/compare_gap.py --base aca61c6 --full --out /tmp/full.json

Из доверенной локальной ревизии выполняется только research/ring_gap.py.
Обе версии запускаются в одном рабочем процессе. Импорт, обмен данными,
повторная проверка и поиск общим алгоритмом не входят в хронометраж.
Аргумент --timeout меняет лимит одного вызова в секундах.
"""

import argparse
import gc
import hashlib
import json
import multiprocessing
import platform
import subprocess
import sys
import time
from math import isfinite
from pathlib import Path
from statistics import median
from types import ModuleType

if __package__:
    from . import check_gap, ring_gap
else:
    import check_gap
    import ring_gap


ROOT = Path(__file__).resolve().parents[1]
QUICK = (*range(1, 26), 31, 51, 99, 100, 127)
FULL = (*QUICK, 199, 200, 255, 511)


def _git(*args):
    return subprocess.check_output(["git", *args], cwd=ROOT)


def _load(source, name):
    """Регистрируем модуль для dataclasses и разрешаем его локальные импорты."""
    module = ModuleType(name)
    module.__file__ = name + ".py"
    module.__package__ = __package__
    sys.modules[name] = module
    exec(compile(source, module.__file__, "exec"), module.__dict__)
    return module


def _worker(channel, sources):
    """Измеряем только exact_separation. Часы CPU принадлежат рабочему потоку."""
    versions = [_load(src, f"_gap_{i}") for i, src in enumerate(sources)]
    gc.disable()
    channel.send("ready")
    while (request := channel.recv()) is not None:
        i, r = request
        run = versions[i].exact_separation
        start = time.perf_counter_ns()
        cpu = time.thread_time_ns()
        result = run(r)
        elapsed = time.thread_time_ns() - cpu
        wall = time.perf_counter_ns() - start
        channel.send((result, elapsed, wall))
        del result


class _Trials:
    """Отдельный процесс позволяет прервать долгий вызов и продолжить опыт."""

    def __init__(self, sources):
        self.sources = sources
        self.process = None

    def close(self):
        if self.process is not None:
            self.channel.send(None)
            self.process.join()
            self.channel.close()
            self.process = None

    def __call__(self, i, r, timeout):
        if self.process is None:
            ctx = multiprocessing.get_context("spawn")
            self.channel, other = ctx.Pipe()
            self.process = ctx.Process(target=_worker, args=(other, self.sources))
            self.process.start()
            other.close()
            if self.channel.recv() != "ready":
                raise RuntimeError("Ошибка запуска рабочего процесса")
        self.channel.send((i, r))
        if self.channel.poll(timeout):
            return self.channel.recv()
        self.process.terminate()
        self.process.join()
        self.channel.close()
        self.process = None
        return None


def _check_general(r, data):
    """Сравниваем со всеми базисами общего поиска без гипотезы о семействе."""
    m, d = data["n"] // 2, data["htg"]
    bases = set(ring_gap._bases(m, d + r))
    predicted = set(check_gap._residual_bases(data["j"], data["w"], data["residual"], r + data["center"]))
    if bases != predicted or ring_gap.minimum(2 * m)[0] != data["cr"]:
        raise ArithmeticError(f"Расхождение с общим перебором при r={r}")
    return len(bases)


def _summary(r, result, samples, timeout):
    """Не заменяем недостающие числа оценками и не включаем проверки в замеры."""
    if result is None:
        return dict(status="timeout", bits=None, samples=[])
    bits = check_gap.check_record(r, result)
    cpu, wall = zip(*samples)
    row = dict(
        status="partial_timeout" if timeout else "ok",
        bits=bits,
        samples=samples,
        median_cpu_ns=median(cpu),
        median_wall_ns=median(wall),
        n_hex=hex(result["n"]),
    )
    if "residual" in result:
        row["bases"] = _check_general(r, result)
    return row


def compare(run, r, timeout):
    """Чередуем ABBA и BAAB. По первому времени выбираем 10, 4, 2 или 1 вызов."""
    values = [None, None]
    samples = [[], []]
    limits = [10, 10]
    expired = [False, False]
    order = []
    for block in range(5):
        a = (r + block) % 2
        for i in (a, 1 - a, 1 - a, a):
            if expired[i] or len(samples[i]) >= limits[i]:
                continue
            order.append(i)
            response = run(i, r, timeout)
            if response is None:
                expired[i] = True
                continue
            result, cpu, wall = response
            if values[i] is None:
                limits[i] = (
                    10 if wall < 30_000_000 else 4 if wall < 130_000_000 else 2 if wall < 900_000_000 else 1
                )
            elif values[i] != result:
                raise ArithmeticError(f"Неустойчивый результат при r={r}, версия {i}")
            values[i] = result
            samples[i].append((cpu, wall))
    base, candidate = [_summary(r, values[i], samples[i], expired[i]) for i in range(2)]
    return dict(r=r, timeout_s=timeout, order=order, base=base, candidate=candidate)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--base", default="aca61c6", help="Доверенная ревизия Git")
    parser.add_argument("--out", type=Path)
    parser.add_argument("--full", action="store_true", help="Добавить 199, 200, 255 и 511")
    parser.add_argument(
        "--timeout", type=float, help="Секунды на один вызов, по умолчанию 38 для 199 и 255, иначе 8"
    )
    args = parser.parse_args()
    if args.timeout is not None and not (isfinite(args.timeout) and args.timeout > 0):
        parser.error("Лимит должен быть конечным положительным числом")
    commit = _git("rev-parse", "--verify", "--end-of-options", args.base + "^{commit}").decode().strip()
    sources = _git("show", f"{commit}:research/ring_gap.py"), Path(ring_gap.__file__).read_bytes()
    run = _Trials(sources)
    rows = []
    try:
        for r in FULL if args.full else QUICK:
            rows.append(compare(run, r, args.timeout or (38 if r in (199, 255) else 8)))
    finally:
        run.close()
    info = dict(
        platform=platform.platform(),
        python=sys.version,
        base=commit,
        head=_git("rev-parse", "HEAD").decode().strip(),
        sha256=dict(
            base=hashlib.sha256(sources[0]).hexdigest(),
            candidate=hashlib.sha256(sources[1]).hexdigest(),
            check=hashlib.sha256(Path(check_gap.__file__).read_bytes()).hexdigest(),
        ),
        order_labels=["base", "candidate"],
        sample_fields=["cpu_ns", "wall_ns"],
        results=rows,
    )
    output = json.dumps(info, indent=2) + "\n"
    if args.out:
        args.out.write_text(output, encoding="utf-8")
    else:
        sys.stdout.write(output)


if __name__ == "__main__":
    main()
