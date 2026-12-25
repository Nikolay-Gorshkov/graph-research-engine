"""Диаметр хордальных колец степени три и сравнение со свободным выбором хорд."""

import argparse
import csv
import hashlib
import io
import math
import sys
from collections import defaultdict
from pathlib import Path

## Каталог данных эксперимента.
ROOT = Path(__file__).resolve().parent
## Первый файл базы Монахова и Монаховой, версия f788ade.
REFERENCE_SHA256 = "158d8b9662d5d001af132110cd7bf0b59e592d416b7c55732f6b1d25be2868f9"


def distances(n: int, chord: int, start: int) -> list[int]:
    """Находит расстояния по списку соседей без предварительного построения графа.

    @param n Чётное число вершин.
    @param chord Нечётный шаг из чётной вершины. Из нечётной шаг имеет обратный знак.
    @param start Начальная вершина.
    @return Расстояния в порядке номеров вершин.
    """
    queue = [start]
    d = [-1] * n
    d[start] = 0
    for u in queue:
        step = chord if u % 2 == 0 else -chord
        for v in ((u + 1) % n, (u - 1) % n, (u + step) % n):
            if d[v] < 0:
                d[v] = d[u] + 1
                queue.append(v)
    return d


def bounded_diameter(n: int, chord: int, upper: int) -> int:
    """Проверяет диаметр до заданного порога, храня по биту на вершину.

    Номера каждой чётности кодируются m битами. При длине хорды 2s+1
    из чётной вершины с индексом i можно попасть в нечётные с индексами
    i, i-1, i+s. Обратно действуют противоположные сдвиги. К маршруту
    можно добавить два шага по ребру туда и обратно. Поэтому достаточно
    проверить два последних множества достижимых вершин разных чётностей.
    Сдвиг на 2 и отражение i -> 1-i позволяют начинать с вершины 0.

    @param n Чётное число вершин.
    @param chord Длина хорды по циклу.
    @param upper Лучший уже достигнутый диаметр.
    @return Точный диаметр, если он не больше upper, иначе upper+1.
    """
    m, s = n // 2, (chord - 1) // 2
    mask = (1 << m) - 1
    even, odd = 1, 0
    for step in range(1, upper + 1):
        if step % 2:
            odd = (even | (even >> 1) | (even << (m - 1)) | (even << s) | (even >> (m - s))) & mask
        else:
            even = (odd | (odd << 1) | (odd >> (m - 1)) | (odd >> s) | (odd << (m - s))) & mask
        if odd == even == mask:
            return step
    return upper + 1


def minimum(n: int) -> tuple[int, list[int]]:
    """Перебирает все нечётные длины хорд от 3 до половины цикла.

    @param n Чётное число вершин, не меньше шести.
    @return Минимальный диаметр и все длины хорд, на которых он достигается.
    """
    if n < 6 or n % 2:
        raise ValueError("Нужно чётное N не меньше 6")
    # Начинаем с шага порядка sqrt(N), чтобы рано останавливать длинные обходы.
    first = min(n // 2, 2 * math.ceil(math.sqrt(n / 4)) + 1)
    if first % 2 == 0:
        first -= 1
    best = max(distances(n, first, 0))
    winners = []
    for chord in range(3, n // 2 + 1, 2):
        diameter = bounded_diameter(n, chord, best)
        if diameter < best:
            best, winners = diameter, []
        if diameter == best:
            winners.append(chord)
    return best, winners


def comparison(atlas: Path) -> str:
    """Строит строки сравнения для общей части двух серий.

    @param atlas Исходная таблица минимумов GRE.
    @return CSV с общим минимумом, минимумом для хордальных колец и разностью.
    """
    with atlas.open(encoding="utf-8-sig", newline="") as stream:
        wheel = sorted(
            (int(row["n"]), int(row["D"]))
            for row in csv.DictReader(stream)
            if row["kind"] == "P" and int(row["k"]) == 3 and int(row["n"]) >= 12
        )
    if [n for n, _ in wheel] != list(range(12, 33, 2)):
        raise ValueError("В atlas.csv ожидалось 11 задач при K = 3 и N от 12 до 32")
    output = io.StringIO()
    writer = csv.writer(output, lineterminator="\n")
    writer.writerow(["N", "K", "D1", "D_CR", "gap", "steps"])
    for n, general in wheel:
        best, winners = minimum(n)
        if best < general:
            raise ValueError(f"При N = {n} найдено колесо лучше общего минимума")
        writer.writerow([n, 3, general, best, best - general, " ".join(map(str, winners))])
    return output.getvalue()


def check_reference(source: Path) -> tuple[int, int]:
    """Сравнивает результат перебора с первым файлом базы хордальных колец.

    @param source Файл chord-opt-12-4000.csv, отдельно полученный у авторов базы.
    @return Число проверенных размеров и число строк публикации.
    """
    if hashlib.sha256(source.read_bytes()).hexdigest() != REFERENCE_SHA256:
        raise ValueError("Нужен исходный chord-opt-12-4000.csv из версии f788ade")
    published = defaultdict(list)
    with source.open(encoding="utf-8-sig", newline="") as stream:
        for row in csv.reader(stream):
            n, chord, d = map(int, row)
            published[n].append((chord, d))
    if sorted(published) != list(range(12, 4001, 2)):
        raise ValueError("Неполный ряд размеров от 12 до 4000")
    for n, values in published.items():
        best, winners = minimum(n)
        if [(chord, best) for chord in winners] != sorted(values):
            raise ValueError(f"Расхождение в диаметре или в списке шагов при N = {n}")
    return len(published), sum(map(len, published.values()))


def main():
    """Сверяет локальную таблицу и при наличии внешнего файла проверяет его отдельно."""
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--write", action="store_true", help="обновить results/chordal.csv")
    parser.add_argument("--reference", type=Path, help="путь к chord-opt-12-4000.csv")
    args = parser.parse_args()
    result = comparison(ROOT / "inputs" / "atlas.csv")
    target = ROOT / "results" / "chordal.csv"
    if args.reference:
        sizes, lines = check_reference(args.reference)
        print(f"Сверено с публикацией {sizes} значений N и {lines} строк")
    if args.write:
        target.write_text(result, encoding="utf-8")
    elif target.read_text(encoding="utf-8") != result:
        sys.exit("Таблица results/chordal.csv не совпадает с расчётом")
    print(result, end="")


if __name__ == "__main__":
    main()
