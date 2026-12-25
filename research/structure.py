"""Проверки вспомогательных конструкций НИР без использования LaTeX как источника.
Только стандартная библиотека. Вывести контрольный результат: python3 -B structure.py --json.
Без ключей сверяются все поля сохранённого протокола. Для общей теоремы нужен текст доказательства.
"""

import csv
import json
import math
import sys
from collections import Counter
from itertools import combinations, permutations
from pathlib import Path

from families import add, diameter, dist, regular

## Каталог сводок и проверочных программ.
ROOT = Path(__file__).resolve().parent


def check_copies(p, b, q):
    """Строит связи заданной степени между копиями пути и проверяет связность.

    @param p Число вершин в одной копии.
    @param b Число одинаковых копий.
    @param q Квота внешних соседей каждой вершины.
    """
    n = p * b
    assert 0 < q <= p * (b - 1) and n * q % 2 == 0
    a = [set() for _ in range(n)]

    def edge(i, j):
        """Добавляет ребро между различными копиями с проверкой отсутствия повтора."""
        i %= n
        j %= n
        assert i % b != j % b
        add(a, i, j)

    if q == 1:
        for z in range(b):
            for t in range(p // 2):
                edge(t * b + z, (p // 2 + t) * b + (z + 1) % b)
        if p % 2:
            assert b % 2 == 0
            for z in range(0, b, 2):
                edge(n - b + z, n - b + z + 1)
    else:
        ds = [d for d in range(1, (n + 1) // 2) if d % b]
        if q % 2 and p % 2:
            for i in range(n // 2):
                edge(i, i + n // 2)
        if q % 2 and p % 2 == 0:
            for i in range(0, n, 2):
                edge(i, i + 1)
            special = min(b + 1, n - (b + 1))
            ds.remove(1)
            ds.remove(special)
            ds.insert(0, special)
        assert len(ds) >= q // 2
        for d in ds[: q // 2]:
            for i in range(n):
                edge(i, i + d)
    regular(a, q)
    assert sum(map(len, a)) == n * q
    for i in range(n - b):
        add(a, i, i + b)
    assert len(dist(a, 0)) == n
    return n * q // 2


def copies():
    """Проверяет достижимость каждой допустимой квоты в заданном диапазоне."""
    tests = edges = 0
    counts = Counter()
    for p in range(2, 13):
        for b in range(2, 10):
            for q in range(1, p * (b - 1) + 1):
                if p * b * q % 2:
                    continue
                edges += check_copies(p, b, q)
                tests += 1
                counts[("q1" if q == 1 else "even" if q % 2 == 0 else "podd" if p % 2 else "peven")] += 1
    assert len(counts) == 4
    return {"tested": tests, "external_edges": edges, "branches": dict(counts)}


def wheels():
    """Сопоставляет два способа подсчёта маршрутов без немедленного возврата по ребру."""
    count = rows = 0
    for ln in (ROOT / "inputs/witness357.jsonl").read_text().splitlines():
        r = json.loads(ln)
        if r["w"] != 1:
            continue
        n = r["n"]
        k = r["k"]
        g = [set() for i in range(n)]
        for i in range(n):
            add(g, i, (i + 1) % n)
        for x, y in r["chords"]:
            add(g, x, y)
        regular(g, k)
        count += 1
        for u in range(n):
            identity = [int(i == u) for i in range(n)]
            top = identity[:]
            prev = None
            paths = {(None, u): 1}
            total = identity[:]
            ds = dist(g, u)
            for j in range(1, 5):
                by_edge = Counter()
                for (old, end), num in paths.items():
                    for y in g[end]:
                        if y != old:
                            by_edge[end, y] += num
                paths = by_edge
                direct = [0] * n
                for (x, y), num in paths.items():
                    direct[y] += num
                updated = [sum(top[y] for y in g[x]) for x in range(n)]
                if j >= 2:
                    updated = [v - (k if j == 2 else k - 1) * a for v, a in zip(updated, prev)]
                assert updated == direct
                assert sum(updated) == k * (k - 1) ** (j - 1)
                total = [s + v for s, v in zip(total, updated)]
                assert [v > 0 for v in total] == [d <= j for d in ds]
                rows += 1
                prev, top = top, updated
    assert count == 113
    return dict(wheels=count, rows=rows, hmax=4)


def prisms():
    """Сравнивает критерий по несмежным парам с прямым вычислением расстояний."""
    family = json.loads((ROOT / "results/family.json").read_text())
    ans = {}
    for label in "PQ":
        c = family[label + "2"]
        n = c["n"]
        base = [set() for i in range(n)]
        for i in range(n):
            add(base, i, (i + 1) % n)
        for x, y in c["F1"]:
            add(base, x, y)
        regular(base, 3)
        good = set()
        diam = Counter()
        for perm in permutations(range(n)):
            matches = all(y in base[x] or perm[x] in base[perm[y]] for x, y in combinations(range(n), 2))
            g = [{v + shift for v in row} for shift in [0, n] for row in base]
            for i, j in enumerate(perm):
                add(g, i, j + n)
            regular(g, 4)
            d = diameter(g)
            assert matches == (d == 2)
            diam[d] += 1
            if matches:
                good.add(perm)

        def inv(p):
            """Вычисляет перестановку для обратного направления между слоями."""
            return tuple(p.index(i) for i in range(n))

        assert {inv(p) for p in good} == good
        cycles = {
            frozenset(
                (min(p[x], p[y]), max(p[x], p[y])) for x, y in combinations(range(n), 2) if y not in base[x]
            )
            for p in good
        }
        ans[label] = dict(
            total=sum(diam.values()),
            n=n,
            d=min(diam),
            cycles=len(cycles),
            directions=2,
            good=len(good),
            fixed=sum(inv(p) == p for p in good),
            classes=len({min(p, inv(p)) for p in good}),
        )
    assert [ans[k]["good"] for k in "PQ"] == [36, 0] and ans["P"]["classes"] == 21
    return ans


def controls():
    """Восстанавливает контрольные таблицы по внешним рёбрам графов."""
    result = json.loads((ROOT / "results/family.json").read_text())
    p2 = result["P2"]
    n = p2["n"]
    missing = set(combinations(range(n), 2))
    for i in range(n):
        missing.remove(tuple(sorted([i, (i + 1) % n])))
    missing -= set(tuple(sorted(z)) for z in p2["F1"])
    pi = {min(x, y): max(x, y) % n for x, y in p2["F2"]}
    mapped = [tuple(sorted([pi[x], pi[y]])) for x, y in sorted(missing)]
    assert len(mapped) == len(set(mapped)) == 6 and not (set(mapped) & missing)

    def fields(v):
        """Нумерует поля строки в порядке обхода."""
        return {f"v{i}": x for i, x in enumerate(v)}

    matrix = {f"r{a}": {} for a in range(7)}
    for x, y in result["Q7"]["F2"]:
        a, z = divmod(x, n)
        b, w = divmod(y, n)
        assert a != b
        matrix[f"r{a}"][f"c{b}"] = z
        matrix[f"r{b}"][f"c{a}"] = w
    assert all(set(row.values()) == set(range(n)) for row in matrix.values())
    f16 = json.loads((ROOT / "results/families.json").read_text())["cubic"]
    starts = f16["n16_starts"]
    return dict(
        missing=fields([i for pair in sorted(missing) for i in pair]),
        mapped=fields([i for pair in mapped for i in pair]),
        matrix=matrix,
        images=fields([pi[i] for i in range(n)]),
        chords=fields([i for edge in f16["n16"] for i in edge]),
        a16=fields(starts[0]),
        b16=fields(starts[2]),
        total16=sum(starts[0]),
        n16=len(starts),
    )


def counters():
    """Проверяет состав каталогов и необходимые условия для второго этапа."""
    q = list(csv.DictReader((ROOT / "inputs/Q.csv").open(encoding="utf-8-sig")))
    p = list(csv.DictReader((ROOT / "inputs/p_tests.csv").open()))
    atlas = list(csv.DictReader((ROOT / "inputs/atlas.csv").open()))
    pairs = {(int(z["n"]), int(z["k"])) for z in q}
    assert pairs == {(int(z["n"]), int(z["k"])) for z in atlas if z["kind"] == "Q"}
    sizes = {
        (int(z["n"]), int(z["k"])): int(z["GRE_full_count"])
        for z in atlas
        if (int(z["n"]), int(z["k"])) in pairs and z["kind"] == "P" and int(z["GRE_complete"]) == 1
    }
    assert set(sizes) == pairs
    assert all(sizes[int(z["n"]), int(z["k"])] == int(z["parents"]) for z in q)
    for r in csv.DictReader((ROOT / "inputs/R.csv").open(encoding="utf-8-sig")):
        assert int(r["D2_H"]) - int(r["D2"]) == 1 - int(r["attains_minimum"])
    result = json.loads((ROOT / "results/family.json").read_text())
    family = {}
    for key, rec in result.items():
        g = [set() for i in range(rec["w"] * rec["n"])]
        for z in range(rec["w"]):
            for i in range(rec["n"]):
                add(g, z * rec["n"] + i, z * rec["n"] + (i + 1) % rec["n"])
            for x, y in rec["F1"]:
                add(g, z * rec["n"] + x, z * rec["n"] + y)
        for x, y in rec["F2"]:
            add(g, x, y)
        regular(g, rec["k"] + rec["l"])
        hist = Counter(val for i in range(len(g)) for val in dist(g, i)[i + 1 :])
        assert max(hist) == rec["D"] and sum(hist.values()) == math.comb(len(g), 2)
        assert [hist[z] for z in range(1, rec["D"] + 1)] == rec["distances"]
        family[key] = dict(
            n=len(g),
            total=sum(hist.values()),
            **{"d" + str(k): v for k, v in hist.items()},
        )
    for r in q:
        n, k, w, l, d = map(lambda x: int(r[x]), ("n", "k", "w", "l", "D2"))
        if l == 1:
            assert (d == 2) == (w == 2 and n <= 2 * k + 1)
            if d <= 3 and w >= 4 and k < n - 1:
                assert 2 * (w - 1) <= n and k >= 2 * w - 5
                if k == 2 * w - 5:
                    assert n == 2 * w - 2
        if d <= 2:
            assert n * (w - 1) <= l * (2 * k + l)
            u, v = divmod(n * w * l // 2, math.comb(w, 2))
            assert sum(
                max(0, n - u - int(i < v)) ** 2 for i in range(math.comb(w, 2))
            ) <= n * w * math.comb(l, 2)
    n3 = {int(z["N"]): int(z["D_A"]) - int(z["D"]) for z in p if z["K"] == "3"}
    gap = max(n3.values())
    first, last = sorted(n for n in n3 if n3[n] == gap)
    incomplete = sum(int(r["GRE_complete"]) == 0 for r in atlas if r["kind"] == "P")
    return dict(
        total=len(atlas),
        family=family,
        control=len(list(csv.DictReader((ROOT / "results/algorithms.csv").open()))),
        interlayers=math.factorial(7),
        placements=math.comb(6, 3) // 2,
        partitions=(math.comb(6, 3) // 2) ** 4,
        inv8=math.factorial(8) // (2**4 * math.factorial(4)),
        p=len(p),
        q=len(q),
        groups=len(pairs),
        unique=len([r for r in q if int(r["parents"]) == 1]),
        multi=len([r for r in q if int(r["parents"]) > 1]),
        change=sum(int(r["lose"]) > 0 for r in q),
        worse=sum(int(r["lose"]) for r in q),
        noncomplete=len([r for r in p if int(r["K"]) + 1 < int(r["N"])]),
        gap=gap,
        first=first,
        last=last,
        not_full=incomplete,
        l1=sum(int(r["l"]) == 1 for r in q),
    )


def main():
    """Сверяет структурные показатели с сохранённым протоколом."""
    if not __debug__:
        raise SystemExit("Уберите -O")
    data = dict(
        copies=copies(),
        controls=controls(),
        routes=wheels(),
        prisms=prisms(),
        grid=counters(),
    )
    if "--json" in sys.argv:
        print(json.dumps(data, ensure_ascii=False, indent=2))
    else:
        assert data == json.loads((ROOT / "results/structure.json").read_text())
        print("Сверены квоты, маршруты, перестановки и границы.")
        print(json.dumps(data, ensure_ascii=False, indent=2))


if __name__ == "__main__":
    main()
