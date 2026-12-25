"""Проверка оснований локальных минимумов для таблицы с девятью задачами.
Проверяем все 5551 строки и независимо решаем два малых типа с паросочетаниями.
Другие типы сопоставляются с протоколами специализированных полных переборов.
"""

import csv
import gzip
import io
import json
import sys
from collections import Counter
from zipfile import ZipFile

from audit_nir import (
    E,
    cycle,
    graph,
    hist,
    index,
    key,
    matchings,
    obj,
    pairs,
    read,
    root,
)


def key5(r):
    """Дополняет параметры цилиндра идентификатором фиксированного колеса.

    @param r Строка таблицы параметров.
    """
    return (*key(r), int(r["wheel_id"]))


def table(archive, file):
    """Читает из архива таблицу и проверяет уникальность комбинаций параметров и оснований.

    @param archive Открытый архив протоколов специальных случаев.
    @param file Имя файла с данными.
    """
    rows = csv.DictReader(io.StringIO(archive.read(file).decode("utf-8-sig")))
    return index(list(rows), key5)


def fixed_threshold(n, H):
    """Проверяет существование перестановки, переводящей каждую несмежную пару в ребро.

    @param n Число вершин в колесе.
    @param H Множество рёбер основания.
    """
    # Прямой поиск перестановки, переводящей все несмежные пары в рёбра H.
    F = pairs(n) - H
    Hh = graph(n, H)
    forb = graph(n, F)

    def rec(p):
        """Достраивает частичное отображение с учётом уже назначенных соседей."""
        j = len(p)
        if j == n:
            return True
        possible = set(range(n)) - set(p)
        for z in forb[j]:
            if z < j:
                possible &= Hh[p[z]]
        return any(rec(p + [u]) for u in possible)

    return rec([])


def check(archive):
    """Проверяет локальные минимумы и протоколы для 193 оснований с потерей одного шага.

    @param archive Открытый архив протоколов специальных случаев.
    """
    base = "analysis/cylinders/"
    tables = {
        "W2L1": table(archive, base + "matching_by_wheel.csv"),
        "W2L2": table(archive, base + "two_regular.csv"),
        "W3L1": table(archive, "proofs/three_wheels.csv"),
        "W4L1": table(archive, base + "four_layers.csv"),
    }
    border = json.loads(archive.read(base + "borderline.json"))["small_case"]
    r = read("inputs/R.csv")
    local = index(r, key5)
    q = index(read("inputs/Q.csv"), key)
    with gzip.open(root / "inputs/R_edges.jsonl.gz", "rt", encoding="utf-8") as f:
        examples = index([json.loads(l) for l in f], key5)
    assert examples.keys() == local.keys()

    failures = Counter()
    matrix = []
    for v, row in local.items():
        n, k, w, l, ref = v
        ex = examples[v]
        assert int(row["D2_H"]) == ex["D"]
        best = int(q[key(row)]["D2"])
        assert best == int(row["D2"]) <= ex["D"]
        # Проверяем рёбра примера, квоту и достижение локальной верхней границы.
        H = cycle(n) | {E(*p) for p in ex["F1"]}
        graph(n, H, k)
        ext = [E(*p) for p in ex["F2"]]
        assert all(x // n != y // n for x, y in ext)
        graph(n * w, ext, l)
        hs = {(x + n * a, y + n * a) for x, y in H for a in range(w)}
        assert max(hist(graph(n * w, hs | set(ext), k + l))) == ex["D"]
        if best == ex["D"]:
            continue
        assert ex["D"] == best + 1
        typ = f"W{w}L{l}"
        assert typ == row["lower"]
        if typ == "W3L2":
            record = border[str(ref)]
            path = base + "borderline.json"
            assert key(row) == (8, 3, 3, 2) and record["labelled_d2"] == 0 and best == 2
            assert cycle(n) | {E(*e) for e in record["chords"]} == H
            # Все инволюции без неподвижных точек. Проверяется необходимое условие.
            trials = 0
            for m in matchings(list(range(n)), pairs(n)):
                trials += 1
                mp = {x: y for x, y in m} | {y: x for x, y in m}
                H2 = {E(mp[x], mp[y]) for x, y in H}
                assert H | H2 | m != pairs(n)
            assert trials == 105
        else:
            record = tables[typ][v]
            path = {
                "W2L1": base + "matching_by_wheel.csv",
                "W2L2": base + "two_regular.csv",
                "W3L1": "proofs/three_wheels.csv",
                "W4L1": base + "four_layers.csv",
            }[typ]
            if typ == "W2L1":
                assert int(record["d2"]) == ex["D"] == 3 and not fixed_threshold(n, H)
            elif typ == "W2L2":
                assert int(record["labelled_d2"]) == 0 and best == 2
            elif typ == "W3L1":
                assert int(record["d"]) == ex["D"] == 4 and int(record["labelled"]) == 0
            else:
                assert typ == "W4L1" and int(record["diameter"]) == ex["D"] == 4
                assert int(record["labelled_d3"]) == 0
        failures[typ] += 1
        matrix.append([*v, best, ex["D"], path])
    expected = Counter({"W2L1": 135, "W2L2": 21, "W3L1": 21, "W4L1": 14, "W3L2": 2})
    assert failures == expected
    fn = root / "local193.csv"
    if "--export" in sys.argv:
        with fn.open("x", encoding="utf-8-sig", newline="") as f:
            wr = csv.writer(f)
            wr.writerow("n k w l wheel_id D_global D_local protocol".split())
            wr.writerows(sorted(matrix))
    else:
        assert [[str(x) for x in row] for row in sorted(matrix)] == [
            list(u.values()) for u in read("local193.csv")
        ]
    print("Проверены примеры всех локальных задач:", len(r))
    print("Нижняя граница следует из общего минимума:", len(r) - len(matrix))
    print(
        "Для большего минимума сверены протоколы:",
        len(matrix),
        dict(sorted(failures.items())),
    )
    print("Для W2L1 и W3L2 дополнительно проверены перестановки и инволюции.")
    # Допустимые совмещения проекций для 12 вершин.
    proj = [r for k, r in tables["W2L2"].items() if k[:4] == (12, 3, 2, 2)]
    sup = list(csv.DictReader(io.StringIO(archive.read("proofs/support12.csv").decode("utf-8-sig"))))
    assert len(proj) == len(sup) == 101
    assert all(int(r["compatible_triples"]) == 0 for r in sup)
    assert not any(int(r["labelled_d2"]) for r in proj)
    summary = dict(
        checked=len(r),
        all_extra=len(matrix),
        equal=len(r) - len(matrix),
        candidates=sum(int(k0["candidates"]) for k0 in proj),
        compare7=len(read("results/seven.csv")),
        support=len(sup),
        **dict(failures),
    )
    assert summary["candidates"] == 236
    if "--local-fields" in sys.argv:
        with (root / "local_fields.json").open("x", encoding="utf8") as f:
            json.dump(summary, f, ensure_ascii=False, indent=2, sort_keys=True)
            f.write("\n")
    else:
        assert obj("local_fields.json") == summary
    print("Сверены кандидаты для 12 вершин и протоколы проверок всех оснований.")
    # Контроль обратного примера на третьем основании. Отрицательные случаи проверены выше.
    small = []
    for k, v in sorted(border.items()):
        H = cycle(8) | {E(*e) for e in v["chords"]}
        assert cycle(8) | {E(*e) for e in examples[(8, 3, 3, 2, int(k))]["F1"]} == H
        count = 0
        solutions = set()
        for m in matchings(list(range(8)), pairs(8)):
            count += 1
            mp = {x: y for x, y in m} | {y: x for x, y in m}
            translated = {E(mp[x], mp[y]) for x, y in H}
            if len(H) + len(translated) + len(m) == len(H | translated | m) == 28:
                solutions.add(tuple(mp[x] for x in range(8)))
        assert count == 105 and solutions == {tuple(a) for a in v["involutions"]}
        assert bool(solutions) == (examples[(8, 3, 3, 2, int(k))]["D"] == 2)
        small.append(len(solutions))
    assert small == [0, 0, 2]
    print("Число разложений по порядку wheel_id для задачи (8,3,3,2):", small)


if __name__ == "__main__":
    with ZipFile(root / "Специальные случаи.zip") as source:
        check(source)
