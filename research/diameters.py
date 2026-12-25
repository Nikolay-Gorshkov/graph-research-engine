"""Сводные таблицы диаметров для просмотра на GitHub."""

import argparse
import csv
from collections import Counter, defaultdict
from pathlib import Path

## Каталог исходной и сводной таблиц.
ROOT = Path(__file__).resolve().parent


def render(source):
    """Группирует значения K для колёс и L для цилиндров по достигнутому минимуму.

    @param source Исходная таблица CSV.
    @return Текст Markdown с одной записью на каждую точку эксперимента.
    """
    tables = defaultdict(lambda: defaultdict(lambda: defaultdict(list)))
    counts = Counter()
    points = set()
    extra = 0
    with source.open(encoding="utf-8-sig", newline="") as stream:
        for row in csv.DictReader(stream):
            n, k, w, l, diameter = (int(row[key]) for key in "nkwlD")
            point = n, k, w, l
            if point in points or diameter not in range(1, 5):
                raise ValueError(f"Проверьте параметры и диаметр в точке {point}")
            if (w == 1 and (row["kind"] != "P" or l != 0)) or (
                w != 1 and (row["kind"] != "Q" or w < 2 or l < 1)
            ):
                raise ValueError(f"Тип задачи расходится с параметрами {point}")
            points.add(point)
            counts[w] += 1
            additional = row["scope"] == "additional"
            if row["scope"] not in {"additional", "GRE+check"} or additional != (row["GRE_proved"] == "0"):
                raise ValueError(f"Неизвестный статус минимума {point}")
            extra += additional
            key = (n,) if w == 1 else (n, k)
            tables[w][key][diameter].append((k if w == 1 else l, additional))

    lines = [
        "# Минимальные диаметры",
        "",
        " · ".join("[Колёса](#колёса)" if w == 1 else f"[W = {w}](#w--{w})" for w in sorted(tables))
        + " · [Блоки](results/blocks.csv) · [Хорды одной длины](results/equal_chords.csv)",
        "",
        f"В [исходной таблице](inputs/atlas.csv) {len(points)} задач. Столбец **D** содержит итоговый минимум. "
        f"Для {extra} задач со знаком † потребовалась [дополнительная проверка](verification.md). "
        "Прочерк означает, что таких параметров в выборке нет.",
        "",
        "В таблице колёс найдите число вершин N и степень K. Для цилиндра выберите число слоёв W, "
        "затем строку с нужными N и K. В ячейках указано число внешних соседей L. "
        "Заголовок столбца даёт минимальный диаметр.",
        "",
        "Например, при N = 6 и K = 3 колесо имеет минимум 2. Для двух слоёв при L = 1 "
        "общий минимум также равен 2. При фиксированном основании ответ может быть другим. "
        "В [таблице по основаниям](inputs/R.csv) это поле `D2_H`.",
    ]
    for w, rows in sorted(tables.items()):
        wheels = w == 1
        title = "Колёса" if wheels else f"W = {w}"
        param = "K" if wheels else "L"
        labels = ["N"] if wheels else ["N", "K"]
        labels.extend(f"{param} при D = {d}" for d in range(1, 5))
        lines.extend(["", "## " + title, "", f"Число задач — {counts[w]}.", ""])
        lines.append("| " + " | ".join(labels) + " |")
        lines.append("|" + " ---: |" * len(labels))
        for key, groups in sorted(rows.items()):
            cells = [str(value) for value in key]
            for d in range(1, 5):
                values = (str(value) + ("†" if mark else "") for value, mark in sorted(groups[d]))
                cells.append(", ".join(values) or "—")
            lines.append("| " + " | ".join(cells) + " |")
        if wheels:
            lines.extend(
                [
                    "",
                    "[Сравнение с хордальными кольцами степени три](README.md#хордальные-кольца-степени-три) · [CSV](results/chordal.csv)",
                ]
            )
    return "\n".join(lines) + "\n"


def main():
    """Сверяет опубликованное представление с CSV либо обновляет его по ключу --write."""
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--write", action="store_true", help="Обновить таблицы Markdown")
    args = parser.parse_args()
    target = ROOT / "diameters.md"
    data = render(ROOT / "inputs" / "atlas.csv")
    if args.write:
        target.write_text(data, encoding="utf-8")
    elif target.read_text(encoding="utf-8") != data:
        raise SystemExit("Таблицы расходятся с inputs/atlas.csv")
    print("Таблицы диаметров согласованы с inputs/atlas.csv")


if __name__ == "__main__":
    main()
