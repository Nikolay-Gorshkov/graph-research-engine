"""Пересчёт чисел в НИР по первичной выгрузке и файлам независимых проверок.
Python 3.11+, только стандартная библиотека. Путь запуска произволен.
Без --export входы и результаты не меняются. С --export формируется новый файл.
"""

import csv
import hashlib
import json
import sys
from collections import Counter, defaultdict, deque
from itertools import combinations, permutations
from math import comb
from pathlib import Path

if not __debug__:
    raise SystemExit("Запустите без -O")
## Каталог выгрузок и протоколов проверки.
root = Path(__file__).resolve().parent


def read(path):
    """Читает строки CSV из каталога эксперимента, учитывая возможную метку UTF-8.

    @param path Путь к файлу.
    """
    with (root / path).open(encoding="utf-8-sig", newline="") as f:
        return list(csv.DictReader(f))


def obj(path):
    """Загружает JSON по пути относительно каталога эксперимента.

    @param path Путь к файлу.
    """
    return json.loads((root / path).read_text(encoding="utf-8"))


def key(r):
    """Извлекает кортеж целочисленных параметров N, K, W, L.

    @param r Строка таблицы параметров.
    """
    return tuple(int(r[x]) for x in "nkwl")


def task(r):
    """Возвращает обозначение части реестра и номер задачи внутри неё.

    @param r Строка таблицы параметров.
    """
    return r["shard"], r["task"]


def index(rows, f):
    """Индексирует строки с проверкой уникальности ключей.

    @param rows Строки входной таблицы.
    @param f Функция извлечения уникального ключа.
    """
    d = {f(r): r for r in rows}
    assert len(d) == len(rows)
    return d


def registry():
    """Сопоставляет строки основной серии с выгрузкой run-492 и проверяет итоговые счётчики."""
    a, q, r = [read("inputs/" + f + ".csv") for f in ("atlas", "Q", "R")]
    init = index(read("run-492/summary.csv"), task)
    local = index(read("run-492/parents.csv"), task)
    assert index(a, task).keys() == init.keys()
    assert index(r, task).keys() == local.keys()
    assert len(init) == obj("run-492/totals.json")["registered"]
    assert len(local) == obj("run-492/totals.json")["local_tasks"]
    res = {}
    for k in "PQ":
        rows = [u for u in a if u["kind"] == k]
        for u in rows:
            old = init[task(u)]
            assert key(u) == key(old) and k == old["kind"]
            assert old["version"] == "0.1.1.dev0"
            assert all(u["GRE_" + x] == old[x] for x in ("lb", "ub", "proved", "complete"))
            assert int(old["lb"]) <= int(u["D"]) <= int(old["ub"])
            assert (old["proved"] == "1") == (old["lb"] == old["ub"])
        c = Counter(int(u["D"]) for u in rows)
        assert set(c) <= {1, 2, 3, 4}
        res[k] = dict(
            total=len(rows),
            initial=sum(int(u["GRE_proved"]) for u in rows),
            extra=sum(u["GRE_proved"] == "0" for u in rows),
            full=sum(int(u["GRE_complete"]) for u in rows),
            moore=sum(u["lower"] == "Moore" for u in rows),
            **{"d" + str(d): v for d, v in c.items()},
        )
    bykey = index(a, key)
    parents = defaultdict(list)
    for u in r:
        old = local[task(u)]
        assert key(u) == key(old) and u["wheel_id"] == old["ref"]
        assert (u["GRE_lower"], u["GRE_upper"]) == (old["lb"], old["ub"])
        assert int(old["lb"]) <= int(u["D2_H"]) <= int(old["ub"])
        assert (u["attains_minimum"] == "1") == (u["D2_H"] == u["D2"])
        parents[key(u)].append(u)
    different = []
    assert parents.keys() == index(q, key).keys() == {key(z) for z in a if z["kind"] == "Q"}
    for u in q:
        n, k, w, l = key(u)
        group = parents[key(u)]
        assert len(group) == len(index(group, lambda x: x["wheel_id"])) == int(u["parents"])
        assert int(bykey[n, k, 1, 0]["GRE_full_count"]) == len(group)
        spectrum = Counter(x["D2_H"] for x in group)
        assert spectrum == json.loads(u["spectrum"])
        assert min(map(int, spectrum)) == int(u["D2"]) == int(bykey[key(u)]["D"])
        assert all(x["D2"] == u["D2"] for x in group)
        assert spectrum[u["D2"]] == int(u["win"]) and len(group) - int(u["win"]) == int(u["lose"])
        if len(spectrum) > 1:
            different.append(
                dict(
                    n=n,
                    k=k,
                    w=w,
                    l=l,
                    win=int(u["win"]),
                    lose=int(u["lose"]),
                    d=int(u["D2"]),
                    other=max(map(int, spectrum)),
                )
            )
        if u["classes"]:
            assert int(u["classes"]) == sum(int(x["classes"]) for x in group if x["attains_minimum"] == "1")
        if w == 2 and l == 1:
            assert (int(u["D2"]) == 2) == (n <= 2 * k + 1)
    res["P"]["known"] = sum(bool(z["GRE_full_count"]) for z in a if z["kind"] == "P")
    res["Q"].update(
        known=sum(bool(u["classes"]) for u in q),
        multi=sum(len(g) > 1 for g in parents.values()),
        change=len(different),
        groups=len({key(u)[:2] for u in q}),
        local=len(r),
        loc_init=sum(u["GRE_lower"] == u["GRE_upper"] for u in r),
        upper_order=max(key(u)[0] * key(u)[2] for u in q),
        **{"w" + str(w): sum(key(u)[2] == w for u in q) for w in range(2, 6)},
    )
    assert {key(u)[2] for u in q} == set(range(2, 6))
    res["diff"] = {"q" + str(i): row for i, row in enumerate(different, 1)}
    tests = read("inputs/p_tests.csv")
    domain = {
        (n, k)
        for n in range(4, 33)
        for k in range(3, n)
        if (n * k) % 2 == 0
        and (
            n <= 16 or 17 <= n <= 24 and k <= 6 or n >= 25 and k <= 4 or k == n - 1 and (n <= 22 or n == 32)
        )
    }
    assert domain == index(tests, lambda z: (int(z["N"]), int(z["K"]))).keys()
    for t in tests:
        n, k = int(t["N"]), int(t["K"])
        assert bykey[n, k, 1, 0]["D"] == t["D"]
        assert bool(t["D_A"]) == (k % 2 == 1)
    for c in "AST":
        subset = [z for z in tests if z["D_" + c]]
        assert all(int(z["D_" + c]) >= int(z["D"]) for z in subset)
        res[c] = dict(
            total=len(subset),
            same=sum(z["D_" + c] == z["D"] for z in subset),
            loss=sum(z["D_" + c] != z["D"] for z in subset),
            full=sum(int(z["all_" + c]) for z in subset),
        )
        assert all((z["D_" + c] == z["D"]) == (z[c + "_exists"] == "1") for z in subset)
    assert res["P"]["total"] == len(domain)
    for k in "PQ":
        for field in (
            "total",
            "initial",
            "extra",
            "d1",
            "d2",
            "d3",
            "d4",
            "full",
            "known",
        ):
            assert res[k][field] == obj("results/checked.json")[k][field]
    return res


def E(a, b):
    """Упорядочивает концы неориентированного ребра.

    @param a Первый конец ребра.
    @param b Второй конец ребра.
    """
    assert a != b
    return tuple(sorted((a, b)))


def pairs(n):
    """Строит множество всех неупорядоченных пар разных вершин.

    @param n Число вершин в колесе.
    """
    return set(combinations(range(n), 2))


def graph(n, edges, deg=None):
    """Строит списки смежности и при заданной степени проверяет регулярность.

    @param n Число вершин в колесе.
    @param edges Неориентированные рёбра в нумерации с нуля.
    @param deg Требуемая степень вершины.
    """
    adj = [set() for _ in range(n)]
    for x, y in edges:
        assert 0 <= x < n and 0 <= y < n and x != y and y not in adj[x]
        adj[x].add(y)
        adj[y].add(x)
    if deg is not None:
        assert all(len(s) == deg for s in adj)
    return adj


def levels(adj, start):
    """Вычисляет расстояния от начальной вершины поиском в ширину.

    @param adj Списки смежности графа.
    @param start Номер исходной вершины.
    """
    d = {start: 0}
    q = deque([start])
    while q:
        x = q.popleft()
        for y in adj[x]:
            if y not in d:
                d[y] = d[x] + 1
                q.append(y)
    assert len(d) == len(adj)
    return d


def hist(adj):
    """Считает неупорядоченные пары по длине кратчайшего пути.

    @param adj Списки смежности графа.
    """
    return Counter(j for x in range(len(adj)) for y, j in levels(adj, x).items() if y > x)


def cycle(n):
    """Строит множество рёбер выделенного цикла.

    @param n Число вершин в колесе.
    """
    return {E(i, (i + 1) % n) for i in range(n)}


def joined(n, edges, p):
    """Соединяет две точные копии основания паросочетанием, заданным перестановкой.

    @param n Число вершин в колесе.
    @param edges Неориентированные рёбра в нумерации с нуля.
    @param p Номера партнёров в другой копии.
    """
    assert sorted(p) == list(range(n))
    return edges | {(n + i, n + j) for i, j in edges} | {(i, n + x) for i, x in enumerate(p)}


def syms(n, edges):
    """Перечисляет различные образы набора рёбер при поворотах и отражениях цикла.

    @param n Число вершин в колесе.
    @param edges Неориентированные рёбра в нумерации с нуля.
    """
    return {
        tuple(sorted(E((a * i + b) % n, (a * j + b) % n) for i, j in edges))
        for a in (1, -1)
        for b in range(n)
    }


def matchings(vertices, allowed):
    """Порождает совершенные паросочетания, состоящие только из разрешённых пар.

    @param vertices Вершины, которые требуется разбить на пары.
    @param allowed Разрешённые пары вершин.
    """
    if not vertices:
        yield set()
        return
    i, *tail = vertices
    for j in tail:
        if (i, j) in allowed:
            for m in matchings([x for x in tail if x != j], allowed):
                yield m | {(i, j)}


def examples():
    """Проверяет числовые примеры и перестановки из доказательств."""
    hp = cycle(6) | {(0, 2), (1, 4), (3, 5)}
    hq = cycle(6) | {(0, 3), (1, 4), (2, 5)}
    d = {}
    for n in (6, 8, 10):
        labelled = list(matchings(list(range(n)), pairs(n) - cycle(n)))
        C = Counter()
        for m in labelled:
            g = graph(n, m | cycle(n), 3)
            C[max(hist(g)), min(syms(n, m))] += 1
        opt = min(x for x, _ in C)
        d["wheel" + str(n)] = dict(
            total=len(labelled),
            classes=len(C),
            diameter=opt,
            optimal=sum(C[di, key] for di, key in C if di == opt),
            winners=sum(di == opt for di, _ in C),
        )
    a = graph(14, cycle(14) | {E(i, (i + 5) % 14) for i in range(0, 14, 2)}, 3)
    assert max(hist(a)) == 3
    assert [sorted(i for i, j in levels(a, 0).items() if j == t) for t in range(1, 4)] == [
        [1, 5, 13],
        [2, 4, 6, 8, 10, 12],
        [3, 7, 9, 11],
    ]
    a = graph(
        12,
        cycle(12)
        | {
            (0, 2),
            (0, 6),
            (1, 7),
            (1, 9),
            (2, 4),
            (3, 8),
            (3, 10),
            (4, 6),
            (5, 9),
            (5, 11),
            (7, 10),
            (8, 11),
        },
        4,
    )
    assert hist(a) == {1: 24, 2: 42}
    for (u, v), outside in zip(
        [(2, 2), (3, 3), (4, 4), (5, 5), (2, 4)], [[5, 6, 7], [5, 7], [6], [3, 9], [6]]
    ):
        g = graph(12, cycle(12) | {E(i, (i + (u, v)[i % 2]) % 12) for i in range(12)}, 4)
        assert sorted(i for i, j in levels(g, 0).items() if j > 2) == outside

    def wheel20(u, v):
        """Строит колесо порядка 20 со своим шагом для каждой чётности."""
        return graph(
            20,
            cycle(20)
            | {E(i, (i + (u, v)[i % 2]) % 20) for i in range(20)}
            | {(i, i + 10) for i in range(10)},
            5,
        )

    assert hist(wheel20(4, 6)) == {1: 50, 2: 140}
    assert levels(wheel20(4, 4), 0)[7] == 3
    assert min(max(hist(wheel20(u, u))) for u in range(2, 10)) == 3
    for H, edges in [("P", hp), ("Q", hq)]:
        good = set()
        for p in permutations(range(6)):
            g = graph(12, joined(6, edges, p), 4)
            dd = max(hist(g))
            predicted = all(E(p[i], p[j]) in edges for i, j in pairs(6) - edges)
            assert (dd == 2) == predicted
            if predicted:
                good.add(p)
                assert tuple(p.index(i) for i in range(6)) in good or all(
                    E(p.index(i), p.index(j)) in edges for i, j in pairs(6) - edges
                )
        fixed = sum(all(p[p[i]] == i for i in range(6)) for p in good)
        classes = len({min(p, tuple(p.index(i) for i in range(6))) for p in good})
        assert 2 * classes == len(good) + fixed
        d["prism" + H] = dict(good=len(good), involutions=fixed, classes=classes)
    # Проверка пути, числа общих соседей и блока из исходной постановки.
    G = joined(6, hp, [0, 1, 3, 2, 5, 4])
    a = graph(12, G, 4)
    assert Counter(len(a[i] & a[j]) for i, j in pairs(12) - G) == {1: 24, 2: 18}
    assert levels(a, 0)[9] == 2
    assert max(hist(graph(24, joined(12, G, range(12)), 5))) == 3
    # Явная перестановка для блока с четырьмя вершинами в колесе.
    X = joined(4, pairs(4), range(4))
    p = (0, 1, 6, 7, 5, 4, 3, 2)
    assert len(pairs(8) - X) == 12 and all(E(p[i], p[j]) in X for i, j in pairs(8) - X)
    assert hist(graph(16, joined(8, X, p), 5)) == {1: 40, 2: 80}
    d["block"] = dict(order=16, edges=40, none=12, d=2)
    family = obj("results/family.json")
    for name, z in family.items():
        w = z["w"]
        H = hp if name[0] == "P" else hq
        assert H == cycle(6) | {E(*p) for p in z["F1"]}
        edges = {(6 * j + x, 6 * j + y) for j in range(w) for x, y in H}
        assert sorted(x for p in z["F2"] for x in p) == list(range(6 * w))
        assert all(x // 6 != y // 6 for x, y in z["F2"])
        adj = graph(6 * w, edges | {E(*p) for p in z["F2"]}, 4)
        counts = hist(adj)
        assert max(counts) == z["D"] and [counts[t] for t in range(1, z["D"] + 1)] == z["distances"]
        if name == "P4":
            assert all(Counter(levels(adj, i).values()) == {0: 1, 1: 4, 2: 8, 3: 11} for i in range(24))
        d[name] = dict(w=w, D=z["D"], **{"d" + str(i): v for i, v in counts.items()})
    assert len(family) == 12
    seven = read("results/seven.csv")
    assert len(seven) == 46
    assert {h: sum(int(x["s7"]) for x in seven if x["H"] == h) for h in "PQ"} == {
        "P": 0,
        "Q": 420,
    }
    return d


def construction():
    """Проверяет циклическое разложение при обеих чётностях порядка до 64 вершин."""
    total = 0
    for n in range(4, 65):
        v = n - 1
        size = v // 2 if n % 2 else v
        blocks = []
        for j in range(size):
            if n % 2:
                B = {E(x, y) for x, y in combinations(range(v), 2) if (x + y - 2 * j) % v in (0, v - 1)}
                B |= {(j, v), (j + v // 2, v)}
                assert max(hist(graph(n, B, 2))) == n // 2
            else:
                B = {E(x, y) for x, y in combinations(range(v), 2) if (x + y - 2 * j) % v == 0}
                B.add((j, v))
                graph(n, B, 1)
            blocks.append(B)
        assert set.union(*blocks) == pairs(n) and sum(map(len, blocks)) == comb(n, 2)
        for k in range(3, n):
            if n * k % 2 or n > 2 * k + 1:
                continue
            r = v - k
            j = r // 2 if n % 2 else r

            def shift(x):
                """Сдвигает конечные номера по модулю, оставляя выделенную вершину на месте."""
                return v if x == v else (x + j) % v

            H = set.union(*blocks[j:])
            if not n % 2:
                assert max(hist(graph(n, blocks[j] | blocks[j + 1], 2))) == n // 2
            g = graph(n, H, k)
            assert all(g[x] & g[y] and E(shift(x), shift(y)) in H for x, y in pairs(n) - H)
            total += 1
    return dict(nmax=64, instances=total)


def run():
    """Сверяет контрольные суммы источников, сводки и конструкции с опубликованными числами."""
    for name, record in obj("origin.json").items():
        assert hashlib.sha256((root / name).read_bytes()).hexdigest() == record["sha256"], name
    res = registry()
    res.update(examples())
    res["construction"] = construction()
    if "--export" in sys.argv:
        with (root / "nir.json").open("x", encoding="utf-8") as f:
            json.dump(res, f, ensure_ascii=False, indent=2, sort_keys=True)
            f.write("\n")
    else:
        assert obj("nir.json") == res
    print(json.dumps(res, ensure_ascii=False, indent=2, sort_keys=True))
    print("OK. Сверены измерения, перестановки и контрольные конструкции.")


if __name__ == "__main__":
    run()
