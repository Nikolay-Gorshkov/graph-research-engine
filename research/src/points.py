"""Проверка отмеченных путей, длин хорд и границ параметров."""

from itertools import combinations

from facts import fields
from verify import (
    I,
    O,
    P,
    Q,
    distances,
    edges,
    graph,
    load,
    measure,
    paired,
    release,
    rows,
    solutions,
    wheel,
)


def table2():
    """Определяет пары длин хорд для симметричных колёс порядка 12 и степени четыре."""
    choices = {}
    for F in paired(12, 4):
        G = graph(12, 4, F)
        lens = []
        for i in range(12):
            lengths = {min((j - i) % 12, (i - j) % 12) for j in G[i]} - {1}
            assert len(lengths) == 1
            lens.append(lengths.pop())
        assert len(set(lens[::2])) == len(set(lens[1::2])) == 1
        key = tuple(sorted(lens[:2]))
        choices[key] = measure(G)[0]
    assert set(choices) == {(2, 2), (3, 3), (4, 4), (5, 5), (2, 4)}
    order = sorted(choices, key=lambda p: (p[0] != p[1], p))
    return dict(
        even=fields(x for x, y in order),
        odd=fields(y for x, y in order),
        lengths=fields(sorted({v for pair in order for v in pair})),
        mix=fields(order[-1]),
        d=choices[2, 4],
    )


def walk(adj, path):
    """Сверяет рёбра маршрута и равенство его длины расстоянию между концами.

    @param adj Списки смежности графа.
    @param path Последовательность номеров вершин.
    """
    assert all(v in adj[u] for u, v in zip(path, path[1:]))
    assert distances(adj, path[0])[path[-1]] == len(path) - 1
    return fields(path)


def main():
    """Проверяет отмеченные вершины, длины хорд и диапазоны параметров в примерах."""
    if not __debug__:
        raise SystemExit("Запустите без -O")
    f = load(O / "checked.json")
    ex = f["examples"]
    out = {}
    n = 2 * len(P)
    assert [F for F in solutions() if (0, 2) in F] == [P]
    assert wheel(6, 3, P) == (2, False, False, False) and wheel(6, 3, Q) == (2, True, True, True)
    out["six"] = dict(
        n=n,
        k=len(graph(n, 3, P)[0]),
        first=fields(P[0]),
        unused=fields(sorted(set(range(n)) - set(P[0]))),
        f2=fields(P[1]),
        last=fields(P[2]),
    )
    v = ex["eight"]
    eight = {}
    for code in ("left", "right"):
        adj = graph(8, 3, v[code]["F1"])
        eight[code] = walk(adj, v[code]["path"])
        if code == "left":
            assert not adj[1] & adj[5]
        eight["n"] = len(adj)
        eight["k"] = len(adj[0])
    out["eight"] = eight
    for name in ["mixed", "regular", "opposite", "step5", "free12", "mixed20"]:
        d = ex[name]
        n, k = d["n"], d["k"]
        g = graph(n, k, d["F1"])
        a, dist, D = measure(g)
        assert a == d["D"]

        def length(i):
            """Вычисляет циклические длины хорд, выходящих из выбранной вершины."""
            return sorted(min((i - j) % n, (j - i) % n) for j in g[i] if (j - i) % n not in [1, n - 1])

        out[name] = dict(
            n=n,
            k=k,
            diameter=a,
            even=fields(length(0)),
            odd=fields(length(1)),
            start=0,
            second=1,
            hits={str(j): fields(i for i, d in enumerate(D[0]) if d == j) for j in range(1, a + 1)},
        )
        if name in ["mixed", "regular", "opposite", "step5", "mixed20"]:
            assert all(length(i) == length(i % 2) for i in range(n))
        if name == "opposite":
            out[name]["firstmax"] = D[0].index(a)
        if name == "step5":
            assert all((i + 5) % n in g[i] for i in range(0, n, 2))
            out[name]["upper2"] = 1 + k + k * (k - 1)
        if name == "free12":
            out[name]["chords"] = fields(x for edge in edges(d["F1"]) for x in edge)
        if name == "mixed20":
            out[name]["short"] = walk(g, [0, 1, 7])
            rot = graph(20, 5, [(i, (i + 4) % 20) for i in range(20)] + [(i, i + 10) for i in range(10)])
            out[name]["long"] = walk(rot, [0, 1, 11, 7])
            assert not rot[0] & rot[7] and 7 not in rot[1]
            for m in range(2, 10):
                steps = {1, 19, m, 20 - m, 10}
                reached = steps | {0} | {(i + j) % 20 for i in steps for j in steps}
                assert len(reached) <= 18
            out[name]["upper2"] = 1 + len(steps) + 3 * 4
    out["symmetric"] = table2()
    data = {(int(z["N"]), int(z["K"])): z for z in rows(I / "p_tests.csv")}
    assert len(data) == 113

    def check_range(ns, kmax):
        """Подсчитывает допустимые параметры при заданных ограничениях на порядок и степень."""
        pairs = {(n, k) for n in ns for k in range(3, min(n, kmax + 1)) if n * k % 2 == 0}
        assert pairs <= set(data)
        return pairs

    span = check_range(range(4, 17), 15) | check_range(range(17, 25), 6) | check_range(range(25, 33), 4)
    extra = sorted(set(data) - span)
    assert extra == [(n, n - 1) for n in (*range(17, 23), 32)]
    base = [n for n, k in data if k == 3 and int(data[n, k]["D"]) == 3]
    assert sorted(base) == list(range(10, 21, 2))
    assert int(data[22, 3]["D"]) == 4 and int(data[22, 3]["D_A"]) == 6
    assert int(data[20, 5]["D"]) == int(data[20, 5]["D_S"]) < int(data[20, 5]["D_T"])
    out["grid"] = dict(
        start=min(n for n, k in data),
        last=max(n for n, k in data),
        extra_start=extra[0][0],
        extra_end=extra[-2][0],
        extra_last=extra[-1][0],
        k=3,
        plateau_min=min(base),
        plateau_max=max(base),
        rise=min(n for n, k in data if k == 3 and int(data[n, k]["D"]) == 4),
    )
    p = f["two"]["swapP"]
    q = f["two"]["swapQ"]
    assert p["F2"] == q["F2"]
    Gp = graph(6, 3, P, 2, 1, p["F2"])
    Gq = graph(6, 3, Q, 2, 1, q["F2"])
    pi = [v - 6 for u, v in sorted(p["F2"])]
    assert pi == [0, 1, 3, 2, 5, 4]
    assert all(i not in Gq[j] for i, j in combinations([0, 2, 4], 2))
    out["swap"] = dict(perm=fields(pi), part=fields([0, 2, 4]))
    for adj, path, k in [(Gp, [2, 9, 11], "P"), (Gq, [2, 9, 10, 11], "Q")]:
        walk(adj, path)
        out["swap"][k] = fields(a % 6 for a in path)
    walk(graph(6, 3, P, 4, 1, f["four"]["external"]), [0, 7, 6, 23])
    out["path4"] = fields(u % 6 for u in [0, 7, 6, 23])
    d = 4
    h = 3
    n = 6
    sizes = [1] + [d * (d - 1) ** i for i in range(h)]
    assert sizes == [1, 4, 12, 36]
    out["moore"] = dict(h=h, n=n, counts=fields(sizes), bound=sum(sizes), limit=sum(sizes) // n)
    release("points.json", out)
    print("Проверены числовые записи шагов, рёбер, кратчайших путей и диапазонов.")


if __name__ == "__main__":
    main()
