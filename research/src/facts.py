"""Пересчёт чисел в таблицах и примерах по рёбрам и протоколам эксперимента."""

import re
from collections import Counter, defaultdict
from itertools import combinations, permutations, product
from math import comb, factorial

from verify import (
    I,
    O,
    P,
    Q,
    bounds,
    distances,
    fcode,
    graph,
    key,
    load,
    measure,
    release,
    rotating,
    rows,
    sevenchecks,
    solutions,
)


def fields(values):
    """Нумерует извлечённые целые значения в порядке появления в таблице.

    @param values Последовательность чисел в порядке столбцов.
    """
    return {"v%d" % i: int(u) for i, u in enumerate(values)}


def checksteps():
    """Сверяет фактические промежуточные вершины маршрутов на колесе порядка 20."""
    # A signed walk is checked at its actual intermediate vertex, not just as a sum.
    left = [(1,), (1, 1), (4, -1), (4,), (4, 1), (10, -4), (1, 6), (4, 4), (10, -1), (10,)]
    right = [(1,), (1, 1), (-1, 4), (10, -6), (6, -1), (6,), (6, 1), (-6, -6), (10, -1), (10,)]
    F = [(i, (i + (6 if i % 2 else 4)) % 20) for i in range(20)] + [(i, i + 10) for i in range(10)]
    G = graph(20, 5, F)
    for start in range(20):
        hits = set()
        for u, walk in enumerate(right if start % 2 else left, 1):
            for sign in (-1, 1):
                i = start
                for d in walk:
                    j = (i + sign * d) % 20
                    assert j in G[i]
                    i = j
                assert (i - start) % 20 == (sign * u) % 20 and len(walk) <= 2
                hits.add(i)
        assert len(hits) == 19 and start not in hits
    F0 = [(i, (i + 4) % 20) for i in range(20)] + [(i, i + 10) for i in range(10)]
    rot = graph(20, 5, F0)
    assert distances(G, 0)[7] == 2 and 7 in G[1] and 7 not in rot[1]
    assert distances(rot, 0)[7] == 3 and all(y in rot[x] for x, y in [(0, 1), (1, 11), (11, 7)])
    assert not rot[0] & rot[7]
    assert all(len([d for d in distances(graph(20, 5, F), 0) if d <= 2]) <= 18 for F in rotating(20, 5))
    return dict(
        n=len(G),
        k=len(G[0]),
        end=7,
        before=distances(G, 0)[7],
        after=distances(rot, 0)[7],
        left={str(i): fields(map(abs, w)) for i, w in enumerate(left, 1)},
        right={str(i): fields(map(abs, w)) for i, w in enumerate(right, 1)},
    )


def verify4():
    """Проверяет распределение межслойных рёбер в примере с четырьмя слоями."""
    # Two links per layer pair are forced for N=6, K=3, L=1 and D<=3.
    # Label vertices by the two slots used to reach each of the other layers.
    # In H_Q, an internal labelling is determined by the two three-vertex parts.
    idx = {
        (i, j, h): i * 6 + 2 * (j - (j > i)) + h
        for i in range(4)
        for j in range(4)
        if j != i
        for h in (0, 1)
    }
    edges = [(idx[a, b, j], idx[b, a, j]) for a, b in combinations(range(4), 2) for j in (0, 1)]
    variants = []
    for a in range(4):
        S = set(range(a * 6, a * 6 + 6))
        slot = []
        for u, v in combinations(sorted(S - {a * 6}), 2):
            A = {a * 6, u, v}
            slot.append([(i, j) for i in A for j in S - A])
        variants.append(slot)
    # From a closed neighbourhood, three-step reachability is checked by unions.
    check = Counter()
    for parts in product(*variants):
        rows1 = [1 << i for i in range(24)]
        for u, v in edges + sum(parts, []):
            rows1[u] |= 1 << v
            rows1[v] |= 1 << u

        def extend(s):
            """Перебирает допустимые продолжения частичной разметки."""
            out = 0
            while s:
                v = s & -s
                s -= v
                out |= rows1[v.bit_length() - 1]
            return out

        check[all(extend(extend(u)) == 2**24 - 1 for u in rows1)] += 1
    assert check == {False: 10000}
    return dict(cases=sum(check.values()), short=check[True])


def verify_tables(stat):
    """Восстанавливает табличные поля из графов и результатов контрольных переборов.

    @param stat Результаты контрольных вычислений.
    """
    six = sorted(fcode(f) for f in solutions())
    assert len(six) == 4 and [f == tuple(Q) for f in six] == [False, True, False, False]
    tabs = {"t1": {str(i): fields(sum(f, ())) for i, f in enumerate(six)}}
    f12 = stat["examples"]["twelve"]
    tabs["t2"] = {z: fields(f12[z]) for z in f12}
    tabs["t3"] = checksteps()
    g = stat["four"]
    d = defaultdict(list)
    for u, v in g["external"]:
        d[chr(65 + u // 6) + chr(65 + v // 6)].extend([u % 6, v % 6])
    assert len(d) == 6 and all(len(v) == 4 for v in d.values())
    tabs["t5"] = {k: fields(v) for k, v in d.items()}
    for axis, t in stat["moves"].items():
        assert t["pairs"] == sum(t.get(k, 0) for k in ("same", "up", "down"))
        for direction in ("up", "down", "same"):
            t.setdefault(direction, 0)
    return tabs


def check_n4():
    """Проверяет три значения внешней степени на трёх полных слоях порядка четыре."""
    cycle = [(4 * a + i, 4 * ((a + 1) % 3) + i + 2) for a in range(3) for i in (0, 1)]
    pairs = [(4 * a + i, 4 * b + i) for a, b in combinations(range(3), 2) for i in range(4)]
    D = []
    for l, E in enumerate([cycle, pairs, cycle + pairs], 1):
        D.append(measure(graph(4, 3, [(0, 2), (1, 3)], 3, l, E))[0])
    assert D == [3, 2, 2]
    return dict(n=4, k=3, w=3, full=4 * 3 - 1, deg=3 + 3, **fields(D))


def number_placement(F):
    """Подсчитывает различные размеченные образы колеса по всем перестановкам шести вершин.

    @param F Набор хорд выделенного цикла.
    """
    G = graph(6, 3, F)
    return len(
        {
            tuple(sorted(tuple(sorted((P[i], P[j]))) for i in range(6) for j in G[i] if j > i))
            for P in permutations(range(6))
        }
    )


def verify_bounds():
    """Сверяет обоснования нижних границ с соответствующими параметрами."""
    checks = Counter()
    for r in rows(I / "lower.csv"):
        n, k, w, l = key(r)
        d = int(r["D"])
        kind = r["given"]
        if kind == "Moore":
            assert bounds(n * w, k + l) == d
            checks["moore"] += 1
        elif w == 1:
            assert (n, k, d) in [(16, 4, 3), (17, 4, 3), (22, 3, 4), (10, 3, 3)]
            checks["wheel_replay"] += 1
        elif kind == "outside":
            assert d == 3 and l * (1 + 2 * k) + l * (l - 1) < n * (w - 1)
            checks["outside"] += 1
        elif kind == "vacant":
            a = comb(w, 2)
            u, r = divmod(n * w * l // 2, a)
            assert d == 3 and (a - r) * max(n - u, 0) ** 2 + r * max(n - u - 1, 0) ** 2 > n * w * comb(l, 2)
            checks["balance"] += 1
        elif kind in ("one-link", "endpoint-cubic", "endpoint-four", "endpoint-capacity"):
            assert w >= 4 and l == 1 and k < n - 1 and d == 4
            left = [
                (s, r)
                for s in range(2, n // (w - 1) + 1)
                for r in range(1, k + 1)
                if (w - 3) * s <= (k - 1) * r and (n - s) * r <= k * s
            ]
            if left:
                assert k == 2 * w - 5 and left == [(2, 1)] and n > 2 * w - 2
                e = n - 2 * w + 2
                assert 2 * (e + 1) > 2 + e
            checks["endpoints"] += 1
        else:
            assert (n, k, w, l, d) in [(6, 4, 4, 2, 3), (12, 3, 2, 2, 3), (12, 3, 3, 1, 4)]
            checks["cylinder_replay"] += 1
    assert checks == dict(moore=313, wheel_replay=4, outside=22, balance=7, endpoints=8, cylinder_replay=3)
    return checks


def main():
    """Сопоставляет вычисленные поля с контрольной сводкой примеров."""
    if not __debug__:
        raise SystemExit("Запустите без -O")
    stat = load(O / "checked.json")
    stat["tables"] = verify_tables(stat)
    stat["lower_breakdown"] = verify_bounds()
    stat["Q4"] = verify4()
    stat["full4"] = check_n4()
    stat["P"]["noncomplete"] = stat["P"]["total"] - stat["P"]["d1"]
    stat["P"]["nonmoore"] = stat["P"]["total"] - stat["Moore"]["P"]
    stat["Q"]["nonmoore"] = stat["Q"]["total"] - stat["Moore"]["Q"]
    a = stat["two"]["P"]
    a["pairs"] = (a["two"] - a["involutions"]) // 2
    assert a["pairs"] + a["involutions"] == a["winners"]
    q7 = load(O / "family.json")["Q7"]
    m = comb(42, 2)
    assert sum(q7["distances"]) == m
    sevenchecks()
    totals = list(map(int, re.findall(r"\d+", (O / "seven.log").read_text())))
    assert totals == [72721, 4, 2059, 23]
    Pn, Qn = number_placement(P), number_placement(Q)
    assert (Pn, Qn) == (60, 10)
    stat["layout"] = dict(
        ways=factorial(6),
        P=Pn,
        Q=Qn,
        matrices=totals[0],
        distance=totals[1],
        short=totals[2],
        types=totals[3],
        dist=fields(q7["distances"]),
        total=m,
        vertices=7 * 6,
    )
    places = 1 + sum(4 * (3**i) for i in range(3))
    assert places == 53 and places // 6 == 8
    stat["height"] = dict(
        N=6,
        K=3,
        L=1,
        h=3,
        n=places,
        bound=places // 6,
        maxW=6 // 2 + 1,
        W=4,
        vertices=len(stat["four"]["all_distances"]),
        edges=len(stat["four"]["external"]),
        counts=fields(stat["tree"]["counts"]),
    )
    assert stat["height"]["maxW"] == stat["height"]["W"] and stat["parents"]["P4"] == 3
    r = [r for r in rows(I / "p_tests.csv") if int(r["K"]) == 3]
    assert [int(r["N"]) for r in r] == list(range(4, 33, 2))
    stat["plot"] = {z: fields(int(x[z]) for x in r) for z in ["N", "D_A", "D"]}
    stat["two"]["P"]["n"] = len(P) * 2
    release("fields.json", stat)
    print("Сверены строки таблиц, длины путей, суммы и числовые поля.")
    print("Четыре слоя H_Q. Проверено разбиений на доли", stat["Q4"])
    print(
        "Арифметика нижних границ. Категории replay требуют отдельных протоколов.",
        dict(stat["lower_breakdown"]),
    )


if __name__ == "__main__":
    main()
