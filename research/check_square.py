"""Контроль всех N=mr², K=(m−1)r, W=m+1, L=1 при m,r≥3 и NW≤4096.

    .venv/bin/python -B research/check_square.py --out /tmp/square.json
    .venv/bin/python -B research/check_square.py --engine /tmp/base --out /tmp/base.json

В --engine указывается корень доверенной сборки с каталогом engine.
Для каждого входа проверяем постановку Q с оптимальным основанием и
постановку со свободным основанием. R относится к конкретному основанию
каждого полученного свидетеля. UNKNOWN не даёт отрицательного результата.

Верхние границы устанавливаем по рёбрам независимо от вычислений GRE.
Нижняя граница четыре использует теорему о квадратных группах для
оснований диаметра два. Опыт проверяет её применимость и арифметику,
а не заменяет доказательство теоремы исчерпывающим перебором.
"""

import argparse
import json
import sys
from math import isqrt
from pathlib import Path

if __package__:
    from .check_groups import _matching, _profile, _wheel
else:
    from check_groups import _matching, _profile, _wheel


def cases():
    """Граница r≥3 даёт m(m+1)≤4096/9. Чётность следует из m(m±1)."""
    for m in range(3, isqrt(4096 // 9) + 1):
        for r in range(3, isqrt(4096 // (m * (m + 1))) + 1):
            yield m, r


def _partition(rows, mate, m, r):
    """При D=3 проверяем также вынужденное равенство всех групп и квот."""
    n = len(rows)
    for a in range(m + 1):
        layer = mate[n * a : n * (a + 1)]
        group = [v // n for v in layer]
        if any(group.count(b) != r * r for b in range(m + 1) if b != a):
            raise ValueError("Группы внешнего паросочетания имеют разный размер")
        for x, neighbors in enumerate(rows):
            counts = [0] * (m + 1)
            for y in neighbors:
                counts[group[y]] += 1
            if any(count != (0 if b in (a, group[x]) else r) for b, count in enumerate(counts)):
                raise ValueError("Нарушена вынужденная квота при диаметре три")


def check(m, r, record, free, bound):
    """По всем парам пересчитываем расстояния в основании и цилиндре."""
    n, k, w = m * r * r, (m - 1) * r, m + 1
    args = n, k, w, 1
    if tuple(record[x] for x in "nkwl") != args or (record.get("scope") == "free") != free:
        raise ValueError("Изменены параметры постановки")
    if record["status"] == "unknown":
        if record["proved"] or any(field in record for field in ("chords", "external", "diameter")):
            raise ValueError("UNKNOWN с заявленным результатом")
        return dict(status="unknown")
    if record["status"] != "verified":
        raise ValueError("Неизвестный тип результата")
    h, e = record["chords"], record["external"]
    if any(type(x) is not int for edges in (h, e) for edge in edges for x in edge):
        raise ValueError("Нецелая метка вершины")
    rows = _wheel(n, k, h)
    mate = _matching(n, w, e)
    base = _profile(rows)
    full = _profile(rows, mate)
    cap, d = len(base), len(full)
    if (record["base_diameter"], record["diameter"]) != (cap, d):
        raise ValueError("Не совпадают пересчитанные диаметры")
    # K<N−1 исключает P=1. За ≤2 шага из вершины достижимо не более
    # 2K+1 вершин других слоёв, поскольку переходы образуют паросочетание.
    if k >= n - 1 or cap < 2 or 2 * k + 1 >= n * m or d < 3:
        raise ValueError("Нарушена элементарная нижняя граница")
    if d == 3:
        _partition(rows, mate, m, r)
    # При cap=2 запрет D=3 следует из необходимого неравенства для
    # повторов пар. Случай равенства (3,3) исключён отдельно в теореме.
    t = m - 1
    if (r - 1) * ((t - 1) * r - 1) <= 2 * t and (m, r) != (3, 3):
        raise ValueError("Не покрыто доказательством для квадратов")
    fixed_lb = 4 if cap == 2 else 3
    lb = 3 if free else fixed_lb
    if d < fixed_lb or record["lower_bound"] != lb:
        raise ValueError("Противоречие между границей и свидетелем")
    if record["base_proved"] != (cap == 2) or record["proved"] != (d == lb and (free or cap == 2)):
        raise ValueError("Неверно указан доказанный оптимум")
    # Дополнительно сверяем правила R с уже независимо полученным пределом.
    if bound(*args, cap, h)[0] != fixed_lb:
        raise ValueError("Неверная граница R при фиксации основания")
    return dict(
        status="minimum" if record["proved"] else "upper",
        base=base,
        full=full,
        lower=lb,
        fixed_lower=fixed_lb,
        fixed_proved=d == fixed_lb,
    )


def run(solver, rules):
    results = []
    for m, r in cases():
        args = m * r * r, (m - 1) * r, m + 1, 1
        row = dict(m=m, r=r, n=args[0], k=args[1], w=args[2], l=1)
        for key in ("q", "free"):
            free = key == "free"
            record = solver.construct(*args, include_edges=True, free_base=free)
            row[key] = check(m, r, record, free, rules.bound)
        results.append(row)
    if len(results) != 80:
        raise ValueError("Изменился диапазон входов")
    q4 = {(x["m"], x["r"]) for x in results if x["q"]["status"] == "minimum" and len(x["q"]["full"]) == 4}
    free3 = {
        (x["m"], x["r"])
        for x in results
        if x["free"]["status"] == "minimum" and len(x["free"]["full"]) == 3
    }
    summary = dict(
        cases=len(results),
        p2=sum(len(x["q"].get("base", [])) == 2 for x in results),
        q4=len(q4),
        free3=len(free3),
        separated=len(q4 & free3),
        separated_m_r=sorted(q4 & free3),
    )
    for key in ("q", "free"):
        rows = [x[key] for x in results]
        summary[key] = dict(
            unknown=sum(row["status"] == "unknown" for row in rows),
            upper=sum(row["status"] == "upper" for row in rows),
            fixed_proved=sum(row.get("fixed_proved", False) for row in rows),
            cylinder_pairs=sum(sum(row.get("full", [])) for row in rows),
        )
    return dict(summary=summary, results=results)


def main():
    parser = argparse.ArgumentParser(
        description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter
    )
    parser.add_argument("--engine", type=Path, default=Path(__file__).resolve().parents[1])
    parser.add_argument("--out", type=Path)
    args = parser.parse_args()
    root = args.engine.resolve()
    sys.path.insert(0, str(root))
    from engine import _native, rules, solver

    if any(Path(mod.__file__).resolve().parent != root / "engine" for mod in (solver, rules, _native)):
        raise ValueError("Загружены модули из другой сборки")
    data = run(solver, rules)
    if args.out:
        args.out.write_text(json.dumps(data, indent=2) + "\n", encoding="utf-8")
    print(json.dumps(data["summary"], ensure_ascii=False))


if __name__ == "__main__":
    main()
