"""Независимый перебор проекций внешних циклов для параметров (12,3,2,2).
Сопоставляются числа кандидатов для каждого класса оптимальных колёс.
"""

import csv
import gzip
import io
import itertools as it
import json
import zipfile
from collections import Counter

from audit_nir import root


def projections(g):
    """Перечисляет способы дополнить дальние пары до проекции внешних циклов.

    @param g Списки смежности графа.
    """
    # Пары на расстоянии >2 требуют общего соседа на противоположной стороне.
    # Достраиваем этот граф до степени два. Кратность два отвечает внешнему циклу длины 4.
    n = len(g)
    far = [set(range(n)) - {i} - s - set().union(*(g[v] for v in s)) for i, s in enumerate(g)]
    if any(len(f) > 2 for f in far):
        return
    res = [2 - len(s) for s in far]

    def fill(i):
        """Достраивает проекцию до степени два с учётом возможной кратности."""
        while i < n and res[i] == 0:
            i += 1
        if i == n:
            used = set()
            cycles = []
            for start in range(n):
                if start in used:
                    continue
                last = -1
                current = start
                cyc = []
                while current not in used:
                    cyc.append(current)
                    used.add(current)
                    next_ = min(far[current] - {last}, default=last)
                    last, current = current, next_
                assert start == current
                cycles.append(tuple(cyc))
            yield tuple(sorted(cycles, key=len))
            return
        if sum(res[i + 1 :]) < res[i]:
            return
        for add in it.combinations_with_replacement([j for j in range(i + 1, n) if res[j]], res[i]):
            if any(add.count(j) > res[j] for j in add):
                continue
            new = set(add) - far[i]
            for j in new:
                far[i].add(j)
                far[j].add(i)
            for j in add:
                res[j] -= 1
            yield from fill(i + 1)
            for j in add:
                res[j] += 1
            for j in new:
                far[i].remove(j)
                far[j].remove(i)

    yield from fill(0)


def maps(a, b):
    """Совмещает циклы одинаковых длин в проекциях двух слоёв.

    @param a Разбиение первой проекции на циклы.
    @param b Разбиение второй проекции на циклы.
    """
    # Две проекции одинаковой длины совмещаем с выбором начала и направления.
    # Для двойного ребра совмещение единственно, оно даёт K(2,2).
    if not a:
        yield ()
        return
    x = a[0]
    m = len(x)
    for t, y in enumerate(b):
        if len(y) != m:
            continue
        for tail in maps(a[1:], b[:t] + b[t + 1 :]):
            for s, j in [(1, 0)] if m == 2 else it.product((-1, 1), range(m)):
                yield tail + tuple((x[i], y[(j + s * r) % m]) for i in range(m) for r in (i, i + 1))


def main():
    """Сверяет 236 совмещений на 101 основании и проверяет покрытие межслойных пар."""
    with zipfile.ZipFile(root / "Специальные случаи.zip") as z:
        expected = {
            int(x["wheel_id"]): int(x["candidates"])
            for x in csv.DictReader(
                io.TextIOWrapper(z.open("analysis/cylinders/two_regular.csv"), encoding="utf-8-sig")
            )
            if x["n"] == "12"
        }

    total = 0
    checked = 0
    seen = set()
    with gzip.open(root / "inputs/R_edges.jsonl.gz") as graphs:
        for rec in map(json.loads, graphs):
            if [rec[k] for k in "nkwl"] != [12, 3, 2, 2]:
                continue
            n = 12
            g = [{(i - 1) % n, (i + 1) % n} for i in range(n)]
            for a, b in rec["F1"]:
                g[a].add(b)
                g[b].add(a)
            ps = list(projections(g))
            c = 0
            for a, b in it.product(ps, ps):
                if list(map(len, a)) != list(map(len, b)):
                    continue
                for links in maps(a, b):
                    assert len(links) == 24 == len(set(links))
                    assert Counter(x for x, y in links) == Counter({v: 2 for v in range(n)})
                    assert Counter(y for x, y in links) == Counter({v: 2 for v in range(n)})
                    covered = set()
                    for u, v in links:
                        covered.add((u, v))
                        covered.update((k, v) for k in g[u])
                        covered.update((u, k) for k in g[v])
                    assert len(covered) < 144
                    c += 1
            assert c == expected[rec["wheel_id"]], (c, expected[rec["wheel_id"]])
            total += c
            checked += 1
            seen.add(rec["wheel_id"])
    assert seen == set(expected) and len(seen) == checked == 101 and total == 236
    print(
        f"Задача (12,3,2,2). Число оснований {checked}, число допустимых совмещений {total}. Полных покрытий нет."
    )


if __name__ == "__main__":
    main()
