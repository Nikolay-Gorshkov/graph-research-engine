"""Повторный исчерпывающий расчёт через пересечения замкнутых шаров радиуса 2."""

import csv
import os
import pathlib
import subprocess
import tempfile
import time

from audit_nir import read, root
from fields_nir import calc


def main():
    """Сравнивает вывод независимого перебора на семи слоях со всеми строками seven.csv."""
    with tempfile.TemporaryDirectory() as tmp:
        exe = pathlib.Path(tmp) / "check"
        subprocess.run(
            [
                os.environ.get("CXX", "c++"),
                "-O3",
                "-std=c++20",
                "-Wall",
                "-Wextra",
                "-pedantic",
                str(root / "independent7.cpp"),
                "-o",
                str(exe),
            ],
            check=True,
        )
        t = time.monotonic()
        out = subprocess.run([str(exe)], capture_output=True, text=True, check=True)
        print("Независимая реализация, секунд:", round(time.monotonic() - t, 2))
        measured = tuple(map(int, out.stderr.split()))
        expected = calc()["order"]
        assert measured == tuple(expected[k] for k in ("matrices", "survivors", "types")), measured
        print("Матрицы с упорядоченной нулевой строкой, прошедшие проверку, типы:", measured)
        lines = list(csv.DictReader(out.stdout.splitlines()))
        assert lines == read("results/seven.csv")
        print("Совпали все", len(lines), "строк итогов по типам матриц и основаниям.")
        for name in ("P", "Q"):
            counts = [sum(int(r["s" + str(i)]) for r in lines if r["H"] == name) for i in range(1, 8)]
            print(name, *counts)


if __name__ == "__main__":
    main()
