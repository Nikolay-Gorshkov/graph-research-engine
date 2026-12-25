"""Проверка опубликованных расчётов без изменения входных данных."""

import argparse
import hashlib
import os
import subprocess
import sys
import tempfile
import time
import zipfile
from pathlib import Path

## Корень комплекта воспроизведения эксперимента.
ROOT = Path(__file__).resolve().parent


def main():
    """Проверяет контрольные суммы и последовательно выполняет выбранный набор программ."""
    parser = argparse.ArgumentParser(description="Проверки к НИР о диаметре графа")
    parser.add_argument(
        "--full",
        action="store_true",
        help="повторить переборы C++20 и специализированные проверки",
    )
    args = parser.parse_args()
    if not __debug__ or sys.version_info < (3, 11):
        raise SystemExit("Нужен Python 3.11+ без -O")
    jobs = []
    digest_file = ROOT / "SHA256SUMS"
    if not digest_file.is_file():
        raise SystemExit("Не найден SHA256SUMS")
    records = digest_file.read_text(encoding="utf-8").splitlines()
    for rec in records:
        expected, name = rec.split("  ", 1)
        if hashlib.sha256((ROOT / name).read_bytes()).hexdigest() != expected:
            raise SystemExit("Изменён файл " + name)
    print("Сверены контрольные суммы файлов комплекта:", len(records), flush=True)

    def invoke(file, *params, base=ROOT):
        """Запускает проверку в отдельном процессе и останавливает серию при первом расхождении."""
        print("Проверка", file, *params, flush=True)
        t = time.monotonic()
        proc = subprocess.run(
            [sys.executable, "-B", file, *params],
            cwd=base,
            stdout=subprocess.PIPE,
            stderr=subprocess.STDOUT,
            text=True,
            env={**os.environ, "PYTHONOPTIMIZE": "", "PYTHONUTF8": "1"},
        )
        if proc.returncode:
            print(proc.stdout, flush=True)
            raise SystemExit(f"Ошибка {file}, код {proc.returncode}")
        jobs.append(file)
        print("  OK", round(time.monotonic() - t, 2), "с", flush=True)

    invoke("src/verify.py", *(["--full"] if args.full else []))
    for file in [
        "src/facts.py",
        "src/points.py",
        "audit_nir.py",
        "fields_nir.py",
        "check_local.py",
    ]:
        invoke(file)
    invoke("equal_chords.py")
    invoke("projections12.py")
    invoke("families.py")
    invoke("structure.py")
    invoke("src/graph_qa.py")
    if args.full:
        invoke("src/algorithms.py")
        invoke("check_seven.py")
        with tempfile.TemporaryDirectory() as temp:
            base = Path(temp)
            with zipfile.ZipFile(ROOT / "Специальные случаи.zip") as z:
                for name in z.namelist():
                    if Path(name).is_absolute() or ".." in Path(name).parts:
                        raise ValueError(name)
                z.extractall(base)
            invoke("tests_wheels/verify.py", base=base)
            invoke("tests_wheels/lemmas.py", base=base)
            invoke("analysis/cylinders/verify.py", base=base)
            invoke("proofs/verify_all.py", "--workers", "3", "--compare", base=base)
    print("Выполнено проверочных программ:", len(jobs))
    print("Выполненные проверки завершились без расхождений.")
    print("Физическая проверка первичного хранилища не входит в этот запуск.")


if __name__ == "__main__":
    main()
