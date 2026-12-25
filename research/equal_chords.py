"""Колёса степени три с хордами общей длины и хордальные кольца.

Размеченные паросочетания перечисляются до отождествления по поворотам
и отражениям. В хордальном кольце шаг из каждой чётной вершины одинаков.
"""

import argparse
import csv
import io
from collections.abc import Iterator
from itertools import product
from math import gcd
from pathlib import Path

## Проверяемая таблица. Перезапись разрешена только с флагом --write.
TABLE = Path(__file__).resolve().parent / "results" / "equal_chords.csv"


def matchings(n: int, length: int) -> Iterator[tuple[int, ...]]:
    """Перечисляет все способы дать каждой вершине одну хорду указанной длины.

    @param n Чётное число вершин цикла, не меньше четырёх.
    @param length Расстояние между концами хорды по исходному циклу.
    @return Для каждого паросочетания кортеж номеров партнёров в порядке вершин.
    """
    if n < 4 or n % 2 or not 2 <= length <= n // 2:
        raise ValueError("Требуются чётное N ≥ 4 и длина от 2 до N/2")
    if 2 * length == n:
        yield tuple((i + length) % n for i in range(n))
        return

    # Разрешённые рёбра распадаются на g циклов длины n/g. На нечётном
    # цикле нет совершенного паросочетания, на чётном их ровно два.
    g = gcd(n, length)
    period = n // g
    if period % 2:
        return
    partner = [0] * n
    for offsets in product((0, 1), repeat=g):
        for r, offset in enumerate(offsets):
            for i in range(offset, period, 2):
                x = (r + i * length) % n
                y = (x + length) % n
                partner[x], partner[y] = y, x
        yield tuple(partner)


def levels(partner: tuple[int, ...], start: int) -> tuple[int, ...]:
    """Считает вершины на каждом расстоянии от заданной, начиная с нулевого.

    @param partner Номера партнёров для хорд в порядке обхода цикла.
    @param start Номер начальной вершины.
    @return Мощности уровней поиска в ширину.
    """
    n = len(partner)
    if not 0 <= start < n:
        raise ValueError("Начальная вершина вне цикла")
    seen = {start}
    frontier = [start]
    counts = []
    while frontier:
        counts.append(len(frontier))
        next_level = []
        for i in frontier:
            for j in ((i - 1) % n, (i + 1) % n, partner[i]):
                if j not in seen:
                    seen.add(j)
                    next_level.append(j)
        frontier = next_level
    return tuple(counts)


def diameter(partner: tuple[int, ...]) -> int:
    """Вычисляет диаметр без предположения о симметрии начальных вершин.

    @param partner Список партнёров, задающий совершенное паросочетание хорд.
    @return Наибольшее расстояние в объединении цикла и паросочетания.
    """
    n = len(partner)
    for i, j in enumerate(partner):
        if not 0 <= j < n or (j - i) % n in (0, 1, n - 1) or partner[j] != i:
            raise ValueError(f"Неверная хорда из вершины {i}")
    return max(len(levels(partner, i)) - 1 for i in range(n))


def ring(n: int, step: int) -> tuple[int, ...]:
    """Строит хордальное кольцо с шагом из каждой чётной вершины вперёд.

    @param n Чётное число вершин.
    @param step Нечётная длина от трёх до половины цикла.
    @return Номера партнёров в хордальном кольце.
    """
    if n % 2 or step % 2 == 0 or not 3 <= step <= n // 2:
        raise ValueError("Недопустимые параметры хордального кольца")
    return tuple((i + step if i % 2 == 0 else i - step) % n for i in range(n))


def witness36() -> tuple[int, ...]:
    """Задаёт 18 хорд длины десять для колеса диаметра пять.

    @return Номера партнёров. Знаки шагов повторяются с периодом четыре.
    """
    return tuple((i + 10 if i % 4 < 2 else i - 10) % 36 for i in range(36))


def comparison() -> str:
    """Сравнивает минимумы на каждом чётном размере от 12 до 36.

    @return CSV с числом размеченных наборов, минимумами и всеми оптимальными длинами.
    """
    output = io.StringIO()
    writer = csv.writer(output, lineterminator="\n")
    writer.writerow(["N", "matchings", "D_equal", "equal_lengths", "D_CR", "ring_lengths", "gap"])
    for n in range(12, 37, 2):
        rings = {s: diameter(ring(n, s)) for s in range(3, n // 2 + 1, 2)}
        best_ring = min(rings.values())
        ring_lengths = [str(s) for s, d in rings.items() if d == best_ring]
        total = 0
        best = n
        winners = set()
        for length in range(2, n // 2 + 1):
            for partner in matchings(n, length):
                total += 1
                d = diameter(partner)
                # Смещение на пути имеет вид x + length * y. Соседние
                # шаги по хордам невозможны, поэтому |y| ≤ ceil(d/2).
                if n > 1 + 2 * d * (d + 1) - 2 * (d // 2) ** 2:
                    raise ArithmeticError(f"Нарушена оценка порядка для N = {n}")
                if d < best:
                    best = d
                    winners.clear()
                if d == best:
                    winners.add(length)
        if best > best_ring:
            raise ArithmeticError(f"Потеряно паросочетание при N = {n}")
        writer.writerow(
            [
                n,
                total,
                best,
                " ".join(map(str, sorted(winners))),
                best_ring,
                " ".join(ring_lengths),
                best_ring - best,
            ]
        )
    return output.getvalue()


def main():
    """Проверяет таблицу и явное построение при N = 36."""
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--write", action="store_true", help="обновить results/equal_chords.csv")
    args = parser.parse_args()
    result = comparison()
    example = witness36()
    if diameter(example) != 5 or any(levels(example, i) != (1, 3, 5, 8, 11, 8) for i in range(36)):
        raise SystemExit("Не воспроизведён пример с 36 вершинами")
    if args.write:
        TABLE.write_text(result, encoding="utf-8")
    elif TABLE.read_text(encoding="utf-8") != result:
        raise SystemExit("results/equal_chords.csv не совпадает с расчётом")
    print(result, end="")


if __name__ == "__main__":
    main()
