"""Сравнение поиска с полным перебором на 22 малых задачах."""

import os
import subprocess
import sys
import tempfile
from pathlib import Path

from verify import I, O, R, key, rows


def main():
    """Сопоставляет результаты поиска с прямым перебором рёбер для 22 малых задач."""
    if not __debug__:
        raise SystemExit("Запустите без -O")
    allrows = rows(I / "atlas.csv")
    chosen = []
    for r in allrows:
        n, k, w, l = key(r)
        if w == 1:
            if not (n <= 8 or k == 3 and n <= 12):
                continue
        elif (n, k, w, l) not in [
            (4, 3, 2, 1),
            (4, 3, 2, 2),
            (4, 3, 3, 1),
            (4, 3, 3, 2),
            (6, 3, 2, 1),
            (6, 3, 2, 2),
            (6, 3, 3, 1),
            (8, 3, 2, 1),
        ]:
            continue
        assert r["GRE_complete"] == "1" and r["GRE_full_count"]
        chosen.append((*key(r), int(r["D"]), int(r["GRE_full_count"])))
    assert len(chosen) == 22 and sum(r[2] == 1 for r in chosen) == 14
    batch = "".join(" ".join(map(str, row)) + "\n" for row in chosen)
    with tempfile.TemporaryDirectory() as tmp:
        exe = Path(tmp) / "algorithms"
        subprocess.run(
            [
                os.environ.get("CXX", "c++"),
                "-O3",
                "-std=c++17",
                "-Wall",
                "-Wextra",
                "-pedantic",
                str(R / "src/algorithms.cpp"),
                "-o",
                str(exe),
            ],
            check=True,
        )
        result = subprocess.run([str(exe)], input=batch, capture_output=True, text=True)
        if result.returncode:
            print(result.stdout[-700:])
            print(result.stderr[-500:])
            result.check_returncode()
        data = result.stdout
    f = O / "algorithms.csv"
    if "--build" in sys.argv and not f.exists():
        f.write_text(data)
    assert f.read_text() == data
    item = rows(f)
    assert len(item) == len(chosen)
    for record, reference in zip(item, chosen):
        assert tuple(int(record[a]) for a in ["n", "k", "w", "l", "diameter", "classes"]) == reference
        assert int(record["connected"]) <= int(record["leaves"])
    print(
        "Псевдокоды. Проверено 14 задач о колесе и 8 о цилиндре. Минимальные диаметры и числа классов совпали во всех случаях."
    )
    print("Обработано полных наборов рёбер", sum(int(r["leaves"]) for r in item))


if __name__ == "__main__":
    main()
