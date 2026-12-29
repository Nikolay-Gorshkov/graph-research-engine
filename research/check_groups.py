"""Независимая проверка двух семейств цилиндров при L=1.

    python3 -B research/check_groups.py
    python3 -B research/check_groups.py --full

Проверяем только возвращённые рёбра. Внутренние рёбра каждой копии
восстанавливаем из выделенного цикла и хорд. Диаметры находим по всем парам
без вызова проверяющих функций GRE и без предположений о симметрии.
Профили в JSON содержат числа неупорядоченных пар на расстояниях 1, 2, ...
Свидетели проверяют достижимость, общий запрет для оснований диаметра 2
требует отдельного доказательства из square_impossible.

При --full последний граф имеет 31 790 вершин. Для него требуются две
битовые матрицы расстояний до заданного порога, суммарно около 260 МиБ.
"""

import argparse
import json
import sys
from pathlib import Path


def _wheel(n, k, chords):
    """Проверяет простоту графа и степень с учётом обязательного цикла."""
    rows = [{(v - 1) % n, (v + 1) % n} for v in range(n)]
    for x, y in chords:
        if not (0 <= x < n and 0 <= y < n) or x == y or y in rows[x]:
            raise ValueError(f"Недопустимая хорда {(x, y)}")
        rows[x].add(y)
        rows[y].add(x)
    if any(len(row) != k for row in rows):
        raise ValueError("Нарушена внутренняя степень")
    return [tuple(row) for row in rows]


def _matching(n, w, external):
    """Проверяет, что переходы образуют совершенное паросочетание между слоями."""
    mate = [-1] * (n * w)
    for x, y in external:
        if not (0 <= x < n * w and 0 <= y < n * w) or x // n == y // n:
            raise ValueError(f"Недопустимый переход {(x, y)}")
        if mate[x] != -1 or mate[y] != -1:
            raise ValueError("Повтор вершины в паросочетании")
        mate[x], mate[y] = y, x
    if -1 in mate:
        raise ValueError("Не все вершины получили внешний переход")
    return mate


def _profile(rows, mate=None):
    """Увеличивает шары всех вершин на один шаг, пока не достигнуты все пары."""
    n = len(rows)
    order = n if mate is None else len(mate)
    balls = [(1 << x) + sum(1 << y for y in row) for x, row in enumerate(rows)]
    if mate is not None:
        balls = [(balls[x % n] << (x // n * n)) | (1 << y) for x, y in enumerate(mate)]
    missing = order * (order - 1) // 2
    profile = []
    while True:
        unseen = (order * order - sum(ball.bit_count() for ball in balls)) // 2
        if unseen >= missing:
            raise ValueError("Несвязный граф")
        profile.append(missing - unseen)
        if not unseen:
            return profile
        if len(profile) >= 4:
            raise ValueError(f"Диаметр превышает четыре, осталось пар {unseen}")
        missing = unseen
        larger = []
        for offset in range(0, order, n):
            layer = balls[offset : offset + n]
            for x, row in enumerate(rows):
                reached = layer[x]
                if mate is not None:
                    reached |= balls[mate[offset + x]]
                for y in row:
                    reached |= layer[y]
                larger.append(reached)
        balls = larger


def _check(r, constructor, expected):
    m = (r + 3) // 2
    n, k, w = m * r * r, (m - 1) * r, m + 1
    result = constructor(n, k, w)
    if result is None:
        raise ValueError(f"Нет конструкции для r={r} и диаметров {expected}")
    chords, external = result
    rows = _wheel(n, k, chords)
    mate = _matching(n, w, external)
    base = _profile(rows)
    full = _profile(rows, mate)
    if (len(base), len(full)) != expected:
        raise ValueError(f"Неожиданные профили при r={r}, {base}, {full}")
    if len(base) == 3:
        # Из каждой вершины ровно (r+1)/2 пропущенных направлений, по r−1
        # остальных точек на каждом. Каждую пару при таком счёте видим дважды.
        if 4 * base[2] != n * (r * r - 1):
            raise ValueError(f"Неверное число дальних пар в основании при r={r}")
    return dict(r=r, n=n, k=k, w=w, l=1, base=base, full=full)


def main():
    parser = argparse.ArgumentParser(
        description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter
    )
    parser.add_argument("--full", action="store_true", help="включить порядки полей 9, 11, 13 и 17")
    args = parser.parse_args()
    sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
    from engine.unequal_groups import four_candidate, nonoptimal_candidate

    cases = []
    for r in (3, 5, 7, 9, 11, 13, 17) if args.full else (3, 5, 7):
        cases.append(_check(r, four_candidate, (2, 4)))
        cases.append(_check(r, nonoptimal_candidate, (3, 3)))
    print(json.dumps(dict(cases=cases, cylinder_pairs=sum(sum(c["full"]) for c in cases)), indent=2))


if __name__ == "__main__":
    try:
        main()
    except (ValueError, ArithmeticError, TypeError) as error:
        raise SystemExit(f"Ошибка проверки. {error}") from None
