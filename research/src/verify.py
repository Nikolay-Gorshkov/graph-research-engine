"""Независимый пересчёт диаметров и сравнение с результатами серии."""

import csv
import gzip
import hashlib
import json
import math
import re
import subprocess
import sys
import tempfile
from collections import Counter, defaultdict, deque
from itertools import combinations, permutations
from pathlib import Path

## Корень комплекта воспроизведения.
R = Path(__file__).resolve().parents[1]
## Входные таблицы и графы.
I = R / "inputs"
## Контрольные результаты переборов.
O = R / "results"


def digest(path):
    """Считает контрольную сумму файла в двоичном режиме.

    @param path Путь к файлу.
    """
    return hashlib.sha256(path.read_bytes()).hexdigest()


def load(path):
    """Загружает входную запись JSON.

    @param path Путь к файлу.
    """
    return json.loads(path.read_bytes())


def rows(path):
    """Читает CSV с заголовком и необязательной меткой UTF-8.

    @param path Путь к файлу.
    """
    with path.open(encoding="utf-8-sig", newline="") as stream:
        return list(csv.DictReader(stream))


def release(path, content):
    """Сравнивает результат с сохранённым JSON. Создание недостающей записи разрешает ключ --build.

    @param path Путь к файлу.
    @param content Повторно вычисленные данные.
    """
    path = O / path
    content = json.dumps(content, ensure_ascii=False, indent=2, sort_keys=True) + "\n"
    if "--build" in sys.argv and not path.exists():
        path.write_text(content, encoding="utf-8")
    assert path.read_text(encoding="utf-8") == content, path


def key(z):
    """Извлекает числовые координаты задачи из строки выгрузки.

    @param z Строка исходной выгрузки.
    """
    return tuple(int(z[i]) for i in ("n", "k", "w", "l"))


def edges(P):
    """Упорядочивает концы каждого ребра, затем сортирует весь набор.

    @param P Набор неориентированных пар.
    """
    return sorted(tuple(sorted(pair)) for pair in P)


def graph(n, k, F, w=1, l=0, E=()):
    """Проверяет квоты, копирует колесо во все слои и строит списки смежности.

    @param n Число вершин в колесе.
    @param k Степень вершины внутри колеса.
    @param F Набор хорд выделенного цикла.
    @param w Число одинаковых слоёв.
    @param l Внешняя степень вершины в цилиндре.
    @param E Межслойные рёбра.
    """
    F = edges(F)
    assert len(set(F)) == len(F) == n * (k - 2) // 2 and all(
        0 <= i < j < n and 1 < j - i < n - 1 for i, j in F
    )
    assert Counter(i for uv in F for i in uv) == Counter({v: k - 2 for v in range(n)})
    E = edges(E)
    assert len(set(E)) == len(E) == n * w * l // 2 and all(
        0 <= i < j < n * w and i // n != j // n for i, j in E
    )
    assert Counter(i for uv in E for i in uv) == Counter({v: l for v in range(n * w)})
    adj = [set() for i in range(n * w)]
    for a in range(w):
        for i, j in F + [(s, (s + 1) % n) for s in range(n)]:
            v, u = a * n + i, a * n + j
            adj[v].add(u)
            adj[u].add(v)
    for i, j in E:
        adj[i].add(j)
        adj[j].add(i)
    assert all(len(s) == k + l for s in adj)
    return adj


def distances(adj, s):
    """Вычисляет длины кратчайших путей от одной вершины.

    @param adj Списки смежности графа.
    @param s Номер исходной вершины.
    """
    d = [-1] * len(adj)
    d[s] = 0
    q = deque([s])
    while q:
        v = q.popleft()
        for u in adj[v]:
            if d[u] < 0:
                d[u] = d[v] + 1
                q.append(u)
    assert min(d) >= 0
    return d


def measure(adj):
    """Возвращает диаметр, гистограмму пар и матрицу расстояний.

    @param adj Списки смежности графа.
    """
    d = [distances(adj, s) for s in range(len(adj))]
    hist = Counter(d[i][j] for i, j in combinations(range(len(adj)), 2))
    return max(hist), [hist[j] for j in range(1, max(hist) + 1)], d


def wheel(n, k, F):
    """Вычисляет диаметр и проверяет ограничения A, S и T на хорды.

    @param n Число вершин в колесе.
    @param k Степень вершины внутри колеса.
    @param F Набор хорд выделенного цикла.
    """
    G = graph(n, k, F)
    steps = [{(u - i) % n for u in adj} - {1, n - 1} for i, adj in enumerate(G)]
    A = k % 2 and all(n // 2 in s for s in steps)
    S = all(s == {(-d) % n for d in s} for s in steps)
    T = all(s == steps[0] for s in steps)
    assert (not T or S) and (not S or k % 2 == 0 or A)
    return measure(G)[0], bool(A), S, T


# An opposite pair of steps at i forces the same pair on the whole orbit of i.
# Exact covering by these orbits, with no quotient or use of the unrestricted answer.
def paired(n, k):
    """Перечисляет колёса с парными шагами, покрывая вершины орбитами циклических сдвигов.

    @param n Число вершин в колесе.
    @param k Степень вершины внутри колеса.
    """
    blocks = []
    for d in range(2, (n - 1) // 2 + 1):
        m = math.gcd(n, d)
        for r in range(m):
            points = range(r, n, m)
            blocks.append((set(points), [(v, (v + d) % n) for v in points]))
    used = set()
    rem = [(k - 2) // 2] * n
    anti = [(i, i + n // 2) for i in range(n // 2)] if k % 2 else []

    # Branch on the first unfilled point, choosing ALL its remaining blocks.
    def visit(F):
        """Выбирает все недостающие орбиты для первой незаполненной вершины."""
        i = next((v for v in range(n) if rem[v]), None)
        if i is None:
            yield edges(F)
            return
        cand = [
            h
            for h, (part, _) in enumerate(blocks)
            if i in part and h not in used and all(rem[v] for v in part)
        ]
        for pick in combinations(cand, rem[i]):
            cnt = Counter(v for h in pick for v in blocks[h][0])
            if any(rem[v] < r for v, r in cnt.items()):
                continue
            for v, r in cnt.items():
                rem[v] -= r
            used.update(pick)
            yield from visit(F + [edge for h in pick for edge in blocks[h][1]])
            used.difference_update(pick)
            for v, r in cnt.items():
                rem[v] += r

    yield from visit(anti)


def rotating(n, k):
    """Перечисляет наборы хорд, инвариантные относительно сдвига на одну позицию.

    @param n Число вершин в колесе.
    @param k Степень вершины внутри колеса.
    """
    for pick in combinations(range(2, (n - 1) // 2 + 1), (k - 2) // 2):
        yield edges(
            [(v, (v + d) % n) for v in range(n) for d in pick]
            + ([(v, v + n // 2) for v in range(n // 2)] if k % 2 else [])
        )


def fcode(F):
    """Получает сравнимый кортеж упорядоченных хорд.

    @param F Набор хорд выделенного цикла.
    """
    return tuple(edges(F))


def canon(F, n):
    """Выбирает наименьший код по всем поворотам и отражениям цикла.

    @param F Набор хорд выделенного цикла.
    @param n Число вершин в колесе.
    """
    return min(fcode([((a + s * i) % n, (a + s * j) % n) for i, j in F]) for a in range(n) for s in (-1, 1))


def solutions(N=6):
    """Перебирает совершенные паросочетания, не содержащие рёбер выделенного цикла.

    @param N Число вершин в колесе.
    """

    def visit(free, arcs):
        """Достраивает паросочетание от свободной вершины с наименьшим номером."""
        if not free:
            yield arcs
            return
        v = min(free)
        for u in sorted(free - {v}):
            if (u - v) % N in (1, N - 1):
                continue
            yield from visit(free - {v, u}, arcs + [(v, u)])

    return list(visit(set(range(N)), []))


## Хорды шестивершинного колеса с треугольниками.
P = [(0, 2), (1, 4), (3, 5)]
## Три противоположные хорды на шести вершинах.
Q = [(0, 3), (1, 4), (2, 5)]


def wheels(p):
    """Сверяет минимумы для колёс с результатами проверок ограничений на хорды.

    @param p Словарь минимумов для заданных N и K.
    """
    z = rows(I / "p_tests.csv")
    examples = {(v["n"], v["k"]): v for v in load(I / "p_examples.json")}
    anti = {u["n"]: u["feasible"] for u in map(json.loads, (O / "anti.jsonl").read_text().splitlines())}
    assert anti == {18: True, 20: True, 22: False, 24: False}
    ds = Counter()
    for r in z:
        n, k, D = map(int, (r["N"], r["K"], r["D"]))
        assert p[n, k] == D
        g = examples[n, k]
        prim = g["base"]
        assert wheel(n, k, prim["f1"])[0] == D
        a = g["asymmetric_optimum"]
        if k < n - 1:
            assert wheel(n, k, a["f1"]) == (D, False, False, False)
        else:
            assert a is None and D == 1
        SS = {}
        tt = set()
        for F in paired(n, k):
            q, A, S, T = wheel(n, k, F)
            assert S and q >= D and fcode(F) not in SS
            SS[fcode(F)] = q
            if T:
                tt.add(fcode(F))
        assert tt == {fcode(F) for F in rotating(n, k)}
        assert min(SS.values()) == int(r["D_S"])
        assert min(SS[F] for F in tt) == int(r["D_T"])
        if k % 2:
            DA = int(r["D_A"])
            assert wheel(n, k, g["antipodal_edges"])[:2] == (DA, True) and DA >= D
            if k == 3:
                assert DA == math.ceil(n / 4)
            elif DA > D:
                assert k == 5 and n in (22, 24) and D == 2 and DA == 3 and not anti[n]
        else:
            assert not r["D_A"]
        for prop in "AST":
            if prop == "A" and not k % 2:
                continue
            got = int(r["D_" + prop]) == D
            assert got == int(r[prop + "_exists"])
            assert (k == n - 1) == int(r["all_" + prop])
            ds[prop + "_total"] += 1
            ds[prop + "_some"] += got
            ds[prop + "_all"] += k == n - 1
            ds[prop + "_loss"] += not got
        ds["S_trials"] += len(SS)
        ds["T_trials"] += len(tt)
        ds["S_not_T"] += int(r["D_S"]) == D < int(r["D_T"])
        if (n, k) == (12, 4):
            q12 = {canon(F, n) for F in SS}
            assert len(q12) == 5 and len(SS) == 6
            assert {SS[F] for F in SS} == {3}
    assert len(z) == len(p) == len(examples) == 113
    assert (ds["S_trials"], ds["T_trials"]) == (4504, 844)
    assert [ds[x + "_some"] for x in "AST"] == [32, 92, 85]
    assert [ds[x + "_all"] for x in "AST"] == [11, 20, 20]
    assert ds["S_not_T"] == 7
    return dict(ds)


def demonstrations():
    """Проверяет заданные наборы хорд и указанные расстояния в примерах."""
    sol = solutions()
    assert {canon(f, 6) for f in sol} == {canon(P, 6), canon(Q, 6)}
    assert len(sol) == 4 and all(wheel(6, 3, f)[0] == 2 for f in sol)
    assert sum(canon(f, 6) == canon(P, 6) for f in sol) == 3
    ex = {"six": {"labelled": len(sol), "P": 3, "Q": 1, "classes": 2, "D": 2}}
    eight = solutions(8)
    hist = Counter(wheel(8, 3, F)[0] for F in eight)
    optimum = {canon(F, 8) for F in eight if wheel(8, 3, F)[0] == 2}
    assert hist == {3: 18, 2: 13} and len(optimum) == 3
    ex["eight"] = dict(labelled=len(eight), classes=len(optimum), D=2, two=hist[2], three=hist[3])
    source = (R / "src/eight.tex").read_text()
    ranges = re.findall(r"\\foreach \\a/\\b in \{([0-7/,]+)\}", source)
    assert len(ranges) == 2
    for s, path, expected, label in zip(
        ranges, [[1, 3, 4, 5], [1, 5]], [[12, 10, 6], [12, 16]], ["left", "right"]
    ):
        F = [tuple(map(int, x.split("/"))) for x in s.split(",")]
        G = graph(8, 3, F)
        d, h, U = measure(G)
        assert all(y in G[x] for x, y in zip(path, path[1:]))
        assert h == expected and U[1][5] == len(path) - 1
        ex["eight"][label] = dict(D=d, F1=edges(F), distances=h, path=path)
    for n, k, F, label, truth in [
        (14, 3, [(i, i + 7) for i in range(7)], "opposite", (4, True, True, True)),
        (14, 3, [(i, (i + 5) % 14) for i in range(0, 14, 2)], "step5", (3, False, False, False)),
        (10, 4, [(i, (i + (4 if i % 2 else 2)) % 10) for i in range(10)], "mixed", (2, False, True, False)),
        (10, 4, [(i, (i + 4) % 10) for i in range(10)], "regular", (2, False, True, True)),
        (
            12,
            4,
            [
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
            ],
            "free12",
            (2, False, False, False),
        ),
        (
            20,
            5,
            [(i, (i + (6 if i % 2 else 4)) % 20) for i in range(20)] + [(i, i + 10) for i in range(10)],
            "mixed20",
            (2, True, True, False),
        ),
    ]:
        assert wheel(n, k, F) == truth
        d, h, D = measure(graph(n, k, F))
        ex[label] = dict(
            n=n,
            k=k,
            D=d,
            F1=edges(F),
            distances=h,
            levels=[[i for i in range(n) if D[0][i] == j] for j in range(d + 1)],
        )
    assert ex["step5"]["levels"][1:] == [[1, 5, 13], [2, 4, 6, 8, 10, 12], [3, 7, 9, 11]]
    checks = {}
    for i, j in [(2, 2), (3, 3), (4, 4), (5, 5), (2, 4)]:
        F = [(a, (a + (j if a % 2 else i)) % 12) for a in range(12)]
        dd = distances(graph(12, 4, F), 0)
        checks[str(i) + str(j)] = [a for a in range(12) if dd[a] > 2]
    assert checks == {"22": [5, 6, 7], "33": [5, 7], "44": [6], "55": [3, 9], "24": [6]}
    assert len(list(rotating(20, 5))) == 8 and min(wheel(20, 5, F)[0] for F in rotating(20, 5)) == 3
    ex["twelve"] = checks
    return ex


def tree(E, G, d):
    """Сверяет рёбра контрольного дерева с уровнями поиска в ширину.

    @param E Межслойные рёбра.
    @param G Списки смежности графа.
    @param d Расстояния от корня дерева.
    """
    src = (R / "src/four.tex").read_text()

    def ids(x):
        """Переводит метку из буквы слоя и локального номера в сквозной индекс."""
        return "ABCD".index(x[0]) * 6 + int(x[1])

    seen = {ids(i): int(j) for i, j in re.findall(r"([A-D][0-5])/[\d.]+/([0-3])", src)}
    assert len(seen) == 24 and [seen[j] for j in range(24)] == d
    allnodes = set()
    for data, style in re.findall(r"\\foreach \\a/\\b in \{([A-D0-5/,]+)\}\s*\{\\draw\[edge,(\w+)\]", src):
        for pair in data.split(","):
            u, v = map(ids, pair.split("/"))
            assert v in G[u] and d[v] == d[u] + 1 and v not in allnodes
            assert style == (
                "across" if u // 6 != v // 6 else "within" if (u - v) % 6 in [1, 5] else "chord"
            )
            allnodes.add(v)
    assert allnodes == set(range(1, 24))
    assert d[23] == 3 and all(y in G[x] for x, y in [(0, 7), (7, 6), (6, 23)])
    return dict(
        vertices=len(seen),
        edges=len(allnodes),
        counts=[d.count(j) for j in range(1, 4)],
        path=[0, 7, 6, 23],
    )


def cylinder_examples():
    """Сравнивает все 720 перестановок для каждого из двух шестивершинных оснований."""
    out = {}
    swap = (0, 1, 3, 2, 5, 4)
    for H, F in [("P", P), ("Q", Q)]:
        trials = Counter()
        winners = set()
        invfixed = 0
        for perm in permutations(range(6)):
            E = [(i, 6 + x) for i, x in enumerate(perm)]
            d, h, dist = measure(graph(6, 3, F, 2, 1, E))
            trials[d] += 1
            if d == 2:
                inv = tuple(perm.index(j) for j in range(6))
                winners.add(min(perm, inv))
                invfixed += perm == inv
            if perm == swap:
                assert dist[2][11] == (2 if H == "P" else 3)
                assert dist[0][9] == 2
                assert d == (2 if H == "P" else 3)
                out["swap" + H] = dict(D=d, d25=dist[2][11], d03=dist[0][9], sizes=h, F2=E)
                if H == "P":
                    assert h == [24, 42]
                    G = graph(6, 3, F, 2, 1, E)
                    cnt = Counter(len(G[i] & G[j]) for i, j in combinations(range(12), 2) if i not in G[j])
                    assert cnt == {1: 24, 2: 18}
                    out["common"] = {str(k): v for k, v in cnt.items()}
        out[H] = dict(
            trials=sum(trials.values()),
            two=trials[2],
            three=trials[3],
            winners=len(winners),
            involutions=invfixed,
        )
        assert sorted(trials) == ([2, 3] if H == "P" else [3])
    assert out["P"] == dict(trials=720, two=36, three=684, winners=21, involutions=6)
    assert out["Q"]["two"] == 0
    return out


def bounds(n, k):
    """Обращает границу Мура для заданного порядка и степени.

    @param n Число вершин в колесе.
    @param k Степень вершины внутри колеса.
    """
    total = 1
    branch = k
    steps = 0
    while total < n:
        total += branch
        steps += 1
        branch *= k - 1
    return steps


def core():
    """Проверяет состав и диаметры основной серии из 357 задач."""
    atlas = rows(I / "atlas.csv")
    maps = {key(z): z for z in atlas}
    assert len(atlas) == len(maps) == 357
    p = {(n, k): int(z["D"]) for (n, k, w, l), z in maps.items() if z["kind"] == "P"}
    q = {(n, k, w, l): int(z["D"]) for (n, k, w, l), z in maps.items() if z["kind"] == "Q"}
    assert len(p) == 113 and len(q) == 244
    assert set(p) == {
        (n, k)
        for n in range(4, 33)
        for k in range(3, n)
        if n * k % 2 == 0
        and (n <= 16 or (n <= 24 and k <= 6) or k <= 4 or (k == n - 1 and (n <= 22 or n == 32)))
    }
    stat = {}
    for s in "PQ":
        sub = [z for z in atlas if z["kind"] == s]
        vals = Counter(int(z["D"]) for z in sub)
        stat[s] = dict(
            total=len(sub),
            initial=sum(int(z["GRE_proved"]) for z in sub),
            full=sum(int(z["GRE_complete"]) for z in sub),
            **{"d" + str(j): v for j, v in vals.items()},
        )
        stat[s]["extra"] = len(sub) - stat[s]["initial"]
    stat["P"]["known"] = stat["P"]["full"]
    stat["Q"]["groups"] = len(set((n, k) for n, k, w, l in q))
    stat["Q"]["Vmax"] = max(n * w for n, k, w, l in q)
    stat["Q"].update({"w" + str(w): v for w, v in Counter(z[2] for z in q).items()})
    examined = set()
    moore = Counter()
    for line in (I / "witness357.jsonl").read_text().splitlines():
        z = json.loads(line)
        n, k, w, l = arg = key(z)
        assert arg not in examined
        examined.add(arg)
        d, h, dists = measure(graph(n, k, z["chords"], w, l, z["external"]))
        assert d == z["D"] == int(maps[arg]["D"])
        assert {str(i + 1): c for i, c in enumerate(h)} == z["pairs"]
        assert wheel(n, k, z["chords"])[0] == p[n, k]
        lb = bounds(n * w, k + l)
        assert d >= lb
        if d == lb:
            moore[maps[arg]["kind"]] += 1
        if arg == (6, 3, 4, 1):
            assert all(Counter(dd) == {0: 1, 1: 4, 2: 8, 3: 11} for dd in dists)
            assert edges(z["chords"]) == P
            assert h == [48, 96, 132]
            stat["tree"] = tree(z["external"], graph(n, k, P, w, l, z["external"]), dists[0])
            stat["four"] = dict(
                external=z["external"],
                all_distances=dists,
                distances=h,
                from0=[[i for i in range(24) if dists[0][i] == j] for j in range(4)],
            )
    assert examined == maps.keys()
    lower = {key(z): z for z in rows(I / "lower.csv")}
    assert lower.keys() == maps.keys()
    for arg, r in lower.items():
        n, k, w, l = arg
        assert int(r["D"]) == int(maps[arg]["D"])
        assert (r["check"] == "Moore") == (bounds(n * w, k + l) == int(r["D"]))
    assert [q[4, 3, 3, u] for u in (1, 2, 3)] == [3, 2, 2]
    assert [p[n, 3] for n in range(10, 24, 2)] == [3, 3, 3, 3, 3, 3, 4]
    assert wheel(22, 3, [(i, i + 11) for i in range(11)])[0] == 6
    stat["bounds_by_kind"] = dict(Counter(z["check"] for z in lower.values()))
    stat["Moore"] = dict(moore)
    return p, q, stat


def local(p, q):
    """Сопоставляет локальные результаты с минимумами основной серии.

    @param p Минимумы первого этапа.
    @param q Минимумы второго этапа.
    """
    grouped = defaultdict(list)
    table = {key(r) + (int(r["wheel_id"]),): r for r in rows(I / "R.csv")}
    assert len(table) == 5551
    control = {}
    examples = {}
    with gzip.open(I / "R_edges.jsonl.gz", "rt") as f:
        for line in f:
            z = json.loads(line)
            n, k, w, l = arg = key(z)
            idx = arg + (z["wheel_id"],)
            rr = table.pop(idx)
            d, h, ds = measure(graph(n, k, z["F1"], w, l, z["F2"]))
            assert d == z["D"] == int(rr["D2_H"]) and h == z["distances"]
            assert ds[z["diametral_pair"][0]][z["diametral_pair"][1]] == d
            assert wheel(n, k, z["F1"])[0] == p[n, k] and d >= q[arg]
            grouped[arg].append((d, rr["classes"], canon(z["F1"], n)))
            if (n, k, l) == (6, 3, 1):
                name = "P" if canon(z["F1"], 6) == canon(P, 6) else "Q"
                control[name + str(w)] = d
                examples[name + str(w)] = z
    assert not table and grouped.keys() == q.keys()
    series = load(I / "seven.json")
    for z in series["examples"]:
        n, k, w, l = key(z)
        d, h, ds = measure(graph(n, k, z["F1"], w, l, z["F2"]))
        assert d == z["D"] and h == z["distances"]
        assert edges(z["F1"]) == (P if z["H"] == "P" else Q)
        control[z["H"] + str(w)] = d
        examples[z["H"] + str(w)] = z
    for H in ["P", "Q"]:
        assert [control[H + str(i)] for i in range(2, 8)] == series["series"][H]
    known = 0
    for r in rows(I / "Q.csv"):
        arg = key(r)
        u = grouped[arg]
        d = min(t[0] for t in u)
        assert d == q[arg] == int(r["D2"])
        assert len(u) == int(r["parents"]) == len({v[2] for v in u})
        winners = [v[1] for v in u if v[0] == d]
        assert len(winners) == int(r["win"])
        if all(winners):
            assert int(r["classes"]) == sum(map(int, winners))
            known += 1
        else:
            assert not r["classes"]
    assert known == 187
    return known, control, examples


def sevenchecks():
    """Сверяет число размещений по типам матриц для семи слоёв."""
    tab = rows(O / "seven.csv")
    assert len(tab) == 46 and len({r["type"] for r in tab}) == 23
    counts = {h: sum(int(r["s7"]) for r in tab if r["H"] == h) for h in "PQ"}
    assert counts == {"P": 0, "Q": 420}
    assert [r["type"] for r in tab if int(r["s7"]) > 0] == ["1" * 21]
    assert "72721, cliques reach <=4 2059, types 23" in (O / "seven.log").read_text()
    return counts


def transitions(p, q):
    """Проверяет изменение диаметра при изменении параметров соседних задач.

    @param p Минимумы первого этапа.
    @param q Минимумы второго этапа.
    """
    totals = defaultdict(Counter)
    for s in rows(I / "transitions.csv"):
        if s["stage"] != "extended":
            continue
        axis = s["axis"]
        others = {
            k: int(v) for k, v in (w.strip().split("=") for w in s["fixed"].replace(";", ",").split(","))
        }
        space, keys = (p, "NK") if axis[0] == "P" else (q, "NKWL")
        for side, which in [("start", "before"), ("end", "after")]:
            others[axis[-1]] = int(s[side])
            assert space[tuple(others[k] for k in keys)] == int(s[which])
        n, k, w, l = [others.get(var, 1 if var == "W" else 0) for var in "NKWL"]
        step = (
            2
            if (
                axis[-1] == "N"
                and (k % 2 or w * l % 2)
                or axis[-1] == "K"
                and n % 2
                or axis[-1] == "W"
                and n * l % 2
                or axis[-1] == "L"
                and n * w % 2
            )
            else 1
        )
        assert step == int(s["end"]) - int(s["start"]) == int(s["step"])
        v = int(s["after"]) - int(s["before"])
        assert v == int(s["change"])
        totals[axis]["pairs"] += 1
        totals[axis][{0: "same", 1: "up", -1: "down"}[v]] += 1
    assert sum(v["pairs"] for v in totals.values()) == 492
    return {k: dict(v) for k, v in totals.items()}


def recompute():
    """Собирает и повторно запускает независимые программы для хорд и семи слоёв."""
    with tempfile.TemporaryDirectory() as temp:
        for name, output, args in [
            ("antipode_rows", "anti.jsonl", ["18", "20", "22", "24"]),
            ("seven", "seven.csv", []),
        ]:
            file = Path(temp) / name
            subprocess.run(
                ["c++", "-std=c++20", "-O3", str(R / "src" / (name + ".cpp")), "-o", str(file)], check=True
            )
            v = subprocess.run([str(file)] + args, check=True, capture_output=True)
            assert v.stdout == (O / output).read_bytes(), output
            if name == "seven":
                assert v.stderr == (O / "seven.log").read_bytes()


def main():
    """Сопоставляет контрольные суммы, графы и числовые результаты основной серии."""
    if not __debug__:
        raise SystemExit("Запустите без -O")
    for f, rec in load(R / "origin.json").items():
        assert digest(R / f) == rec["sha256"], f
    if "--full" in sys.argv:
        recompute()
    p, q, s = core()
    s["hypotheses"] = wheels(p)
    s["examples"] = demonstrations()
    s["two"] = cylinder_examples()
    s["Q"]["known"], s["parents"], ex = local(p, q)
    s["Q"]["local"] = len(rows(I / "R.csv"))
    s["seven"] = sevenchecks()
    s["moves"] = transitions(p, q)
    release("family.json", ex)
    release("checked.json", s)
    print("Проверены примеры и расчёты", s["P"], s["Q"])
    print("Обходы и нижняя оценка по числу вершин совпали", s["Moore"])
    print("Три гипотезы", s["hypotheses"])
    print("Сравнения", s["moves"])
    print("Семь колёс", s["seven"])


if __name__ == "__main__":
    main()
