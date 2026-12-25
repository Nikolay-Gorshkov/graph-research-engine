"""Контрольные построения для колёс, цилиндров и блоков цилиндров."""

import csv
import json
import sys
from collections import Counter, deque
from itertools import combinations, product
from math import comb, isqrt
from pathlib import Path

## Каталог контрольных данных.
ROOT = Path(__file__).resolve().parent


def ceiling(a, b):
    """Вычисляет округлённое вверх частное целых при положительном делителе.

    @param a Делимое.
    @param b Положительный делитель.
    """
    return (a + b - 1) // b


def add(g, x, y):
    """Проверяет отсутствие петли и повтора и добавляет ребро в оба списка смежности.

    @param g Списки смежности графа.
    @param x Первый конец добавляемого ребра.
    @param y Второй конец добавляемого ребра.
    """
    assert x != y and y not in g[x]
    g[x].add(y)
    g[y].add(x)


def regular(g, k):
    """Проверяет степени, симметрию смежности и отсутствие петель.

    @param g Списки смежности графа.
    @param k Требуемая степень каждой вершины графа.
    """
    assert all(len(a) == k and i not in a and all(i in g[j] for j in a) for i, a in enumerate(g))


def dist(g, s):
    """Строит массив расстояний от одной вершины.

    @param g Списки смежности графа.
    @param s Исходная вершина.
    """
    d = [-1] * len(g)
    d[s] = 0
    todo = deque([s])
    while todo:
        i = todo.popleft()
        for j in g[i]:
            if d[j] < 0:
                d[j] = d[i] + 1
                todo.append(j)
    assert min(d) == 0
    return d


def diameter(g):
    """Находит наибольшее из расстояний по всем начальным вершинам.

    @param g Списки смежности графа.
    """
    return max(max(dist(g, x)) for x in range(len(g)))


def within(g, h):
    """Находит первый радиус, при котором каждый шар покрывает весь граф.

    @param g Списки смежности графа.
    @param h Верхняя граница радиуса поиска.
    @return Диаметр графа либо None, если он больше h или граф несвязен.
    """
    n = len(g)
    masks = [1 << i for i in range(n)]
    for r in range(1, h + 1):
        balls = []
        for i, row in enumerate(g):
            b = masks[i]
            for j in row:
                b |= masks[j]
            balls.append(b)
        if min(balls) == (1 << n) - 1:
            return r
        masks = balls
    return None


def cycle(n, chords):
    """Дополняет выделенный цикл заданными хордами.

    @param n Число вершин в колесе.
    @param chords Хорды одной копии колеса.
    """
    g = [set() for _ in range(n)]
    for i in range(n):
        add(g, i, (i + 1) % n)
    for x, y in chords:
        add(g, x, y)
    regular(g, 3)
    return g


def chord(m, s):
    """Строит колесо порядка 2m с хордой от каждой чётной вершины к нечётной.

    @param m Число вершин каждой чётности.
    @param s Сдвиг индекса в нечётной доле.
    """
    return cycle(2 * m, [(2 * i, 2 * ((i + s) % m) + 1) for i in range(m)])


def cubic():
    """Сверяет формулы для противоположных хорд и нечётных шагов, включая шаг пять."""
    with (ROOT / "inputs/p_tests.csv").open() as f:
        atlas = {int(x["N"]): x for x in csv.DictReader(f) if x["K"] == "3"}
    for n, row in atlas.items():
        assert int(row["D_A"]) == int(row["D_S"]) == int(row["D_T"]) == ceiling(n, 4)
        assert (int(row["D"]) == int(row["D_A"])) == (n <= 12)
    f16 = [(0, 5), (1, 7), (2, 11), (3, 10), (4, 14), (6, 12), (8, 13), (9, 15)]
    a = cycle(16, f16)
    r16 = [dict(sorted(Counter(dist(a, i)).items())) for i in range(16)]
    assert diameter(a) == 3 and {x[3] for x in r16} == {6, 7}
    for i in range(16):
        assert {(k + 8) % 16 for k in a[i]} == a[(i + 8) % 16]
        assert {(5 - k) % 16 for k in a[i]} == a[(5 - i) % 16]
    sizes = Counter(tuple(r.values()) for r in r16)

    # Проверяются все вершины малых графов. После 128 вершин достаточно
    # представителей чётного и нечётного классов по сдвигу на две позиции.
    def calc(g):
        """Вычисляет диаметр по всем вершинам или по двум орбитам сдвига на два."""
        if len(g) <= 128:
            return diameter(g)
        return max(max(dist(g, i)) for i in (0, 1))

    n_opp = n_fixed = changing = 0
    for m in range(2, 513):
        a = cycle(2 * m, [(i, i + m) for i in range(m)])
        assert calc(a) == ceiling(m, 2)
        n_opp += 1
        if m < 5:
            continue
        b = chord(m, 2)
        assert calc(b) == ceiling(m + 2, 3)
        n_fixed += 1
        d = dist(b, 0)
        assert max(d[::2]) == 2 * ceiling(m - 1, 6)
        assert max(d[1::2]) == 1 + 2 * ceiling(m - 4, 6)
        if m == 7 or m >= 9:
            assert calc(b) < calc(a)
        s = 1 + isqrt((m - 1) // 2)
        assert 2 * (s - 1) ** 2 < m <= 2 * s * s and 1 <= s <= m - 2
        dvar = calc(chord(m, s))
        bound = 2 * (m // (2 * s) + s - 1) + 1
        assert dvar <= bound and (bound - 1) ** 2 <= 8 * m
        changing += 1
    return dict(
        min_m=2,
        max_m=512,
        opposite=n_opp,
        length5=n_fixed,
        variable=changing,
        original=len(atlas),
        n16=[list(x) for x in f16],
        n16_histograms=[[*k, v] for k, v in sorted(sizes.items())],
        n16_starts=[list(r.values()) for r in r16],
    )


def lee(f, h):
    """Считает целочисленные векторы с ограниченной суммой модулей координат.

    @param f Число координат целочисленного вектора.
    @param h Максимальная сумма модулей координат.
    """
    return sum((1 << j) * comb(f, j) * comb(h, j) for j in range(min(f, h) + 1))


def symmetric():
    """Сравнивает биномиальную формулу для шара Ли с подсчётом по нормам."""
    pairs = 0
    for h in range(0, 7):
        for f in range(1, 6):
            # Динамический подсчёт векторов по норме, без биномиальной формулы.
            by_norm = [1] + [0] * h
            for _ in range(f):
                by_norm = [by_norm[k] + 2 * sum(by_norm[:k]) for k in range(h + 1)]
            assert sum(by_norm) == lee(f, h)
    with (ROOT / "inputs/p_tests.csv").open() as f:
        for row in csv.DictReader(f):
            n, k, h = map(int, (row["N"], row["K"], row["D_T"]))
            assert n <= lee(k // 2, h) + (k % 2) * lee(k // 2, h - 1)
            pairs += 1
    assert pairs == 113
    return dict(tested=pairs, k5h2=lee(2, 2) + lee(2, 1))


def bipartite_diameter(w, n):
    """Строит соединение полных двудольных слоёв и вычисляет его диаметр.

    @param w Число одинаковых слоёв.
    @param n Размер одной доли основания.
    """
    assert w >= 4 and n >= 2 * (w - 1)
    g = [set() for _ in range(2 * w * n)]

    def at(i, c, j):
        """Переводит номер слоя, доли и позиции в общий номер вершины."""
        return 2 * i * n + c * n + j

    for a in range(w):
        for i, j in product(range(n), repeat=2):
            add(g, at(a, 0, i), at(a, 1, j))
    left = {(a, c): deque(at(a, c, i) for i in range(n)) for a in range(w) for c in range(2)}
    for a, b in combinations(range(w), 2):
        for c, d in product(range(2), repeat=2):
            add(g, left[a, c].popleft(), left[b, d].popleft())
    for a in range(w):
        while left[a, 0]:
            add(g, left[a, 0].popleft(), left[(a + 1) % w, 1].popleft())
    assert all(not q for q in left.values())
    regular(g, n + 1)
    for i, row in enumerate(g):
        assert sum(j // (2 * n) != i // (2 * n) for j in row) == 1
    assert within(g, 3) == 3
    if w <= 5:
        assert diameter(g) == 3


def bipartite():
    """Проверяет достижимость заданного диаметра для двудольных оснований."""
    tested = 0
    for w in range(4, 14):
        for n in range(2 * (w - 1), 2 * (w - 1) + 7):
            bipartite_diameter(w, n)
            tested += 1
    # Ни одно собственное подмножество четырёх сочетаний цветов
    # не покрывает всех четырёх требований для разных целевых слоёв.
    types = set(product(range(2), repeat=2))
    for k in range(5):
        for subset in combinations(types, k):
            served = {(1 - c, 1 - d) for c, d in subset}
            assert (served == types) == (k == 4)
    return dict(tested=tested, wmin=4, wmax=13, extra_per_side=6, requirements=len(types))


def extend(rows):
    """Добавляет совершенное паросочетание в двудольном дополнении.

    @param rows Множества соседей каждой вершины первой доли, дополняемые на месте.
    """
    n = len(rows)
    owner = [-1] * n

    def augment(i, seen):
        """Ищет увеличивающий путь от заданной вершины левой доли."""
        for j in range(n):
            if j in rows[i] or j in seen:
                continue
            seen.add(j)
            if owner[j] < 0 or augment(owner[j], seen):
                owner[j] = i
                return True
        return False

    for i in range(n):
        assert augment(i, set())
    assert sorted(owner) == list(range(n))
    for j, i in enumerate(owner):
        assert j not in rows[i]
        rows[i].add(j)


def block_initial(n):
    """Строит начальные межслойные связи и перестановку для двух цилиндров.

    @param n Число вершин в колесе.
    """
    parts = (n // 2, n - n // 2)
    r = ceiling(n, 4)
    rows = [set() for _ in range(n)]
    f = [-1] * (2 * n)
    off = 0
    for i, t in enumerate(parts):
        assert r <= t <= 2 * r
        for x in range(t):
            for d in range(r):
                rows[off + x].add(off + (x + d) % t)
            if i == 0:
                f[off + x] = off + (-x) % t
                f[n + off + x] = n + off + (-x - 1) % t
            else:
                f[off + x] = n + off + x
                f[n + off + x] = off + (x + 1) % t
        off += t
    assert sorted(f) == list(range(2 * n))
    return rows, f


def make_cylinder(n, rows):
    """Соединяет два полных слоя по строкам матрицы смежности.

    @param n Число вершин в колесе.
    @param rows Индексы соседей в противоположном слое по строкам.
    """
    g = [set() for _ in range(2 * n)]
    for i, j in combinations(range(n), 2):
        add(g, i, j)
        add(g, n + i, n + j)
    for i, row in enumerate(rows):
        for j in row:
            add(g, i, n + j)
    return g


def validate_block(n, l, rows, f):
    """Проверяет копии цилиндра, степени и достижимость в построенном блоке.

    @param n Число вершин в колесе.
    @param l Внешняя степень вершины в цилиндре.
    @param rows Списки межслойных соседей внутри цилиндра.
    @param f Перестановка партнёров между цилиндрами.
    @return Измеренные диаметры цилиндра и блока.
    """
    g = make_cylinder(n, rows)
    regular(g, n - 1 + l)
    d2 = within(g, 2)
    assert d2 == (1 if l == n else 2)
    assert all(f[v] in g[f[u]] for u, v in combinations(range(2 * n), 2) if v not in g[u])
    b = [set(row) for row in g] + [{x + 2 * n for x in row} for row in g]
    for i, j in enumerate(f):
        add(b, i, 2 * n + j)
    regular(b, n + l)
    d3 = within(b, 2)
    assert d3 == 2
    if n <= 9:
        assert diameter(b) == d3
    return d2, d3


def small_nonexistence():
    """Исключает диаметр два при пяти вершинах в каждом полном слое и единичных квотах."""
    # Для N=5, L=1 все регулярные двудольные соединения двух полных
    # графов изоморфны. Обратный поиск отображает пары не-соседей в рёбра.
    n = 5
    g = make_cylinder(n, [{i} for i in range(n)])
    vertices = set(range(2 * n))
    order = [k for i in range(n) for k in (i, n + (i + 2) % n)]
    count = Counter()

    def visit(chosen, available):
        """Проверяет продолжения частичного сопоставления вершин двух цилиндров."""
        i = len(chosen)
        count[i] += 1
        if i == 2 * n:
            return
        candidates = available
        for k, v in enumerate(chosen):
            if order[k] not in g[order[i]]:
                candidates = candidates & g[v]
        for v in candidates:
            visit(chosen + [v], available - {v})

    visit([], vertices)
    assert count[2 * n] == 0
    return sum(count.values())


def block_cases():
    """Для каждой пары N и L строит два одинаковых цилиндра и измеряет диаметры.

    @return Итератор по параметрам N, K, W, L, C, M и диаметрам D2, D3.
    """
    for n in range(4, 65):
        # При N > 4L берём L циклических сдвигов и тождественное соответствие.
        # Нижняя оценка для любого соединения доказана в docs/bounds.md, § 8.
        for ell in range(1, ceiling(n, 4)):
            assert n > 4 * ell
            g = make_cylinder(n, [{(i + d) % n for d in range(ell)} for i in range(n)])
            regular(g, n - 1 + ell)
            d2 = within(g, 2)
            assert d2 == 2
            b = [set(row) for row in g] + [{x + 2 * n for x in row} for row in g]
            for i in range(2 * n):
                add(b, i, i + 2 * n)
            regular(b, n + ell)
            d3 = within(b, 3)
            assert d3 == 3
            if n <= 9:
                assert diameter(b) == d3
            yield n, n - 1, 2, ell, 2, 1, d2, d3
        rows, f = block_initial(n)
        for ell in range(ceiling(n, 4), n + 1):
            if ell > ceiling(n, 4):
                extend(rows)
            d2, d3 = validate_block(n, ell, rows, f)
            yield n, n - 1, 2, ell, 2, 1, d2, d3


## Заголовок таблицы для двух цилиндров из полных колёс.
BLOCK_FIELDS = ("n", "k", "w", "l", "c", "m", "D2", "D3")


def blocks():
    """Сверяет измерения для блоков с каждой строкой таблицы и считает граничные случаи."""
    cases = list(block_cases())
    with (ROOT / "results/blocks.csv").open(encoding="utf-8", newline="") as stream:
        reader = csv.reader(stream)
        assert tuple(next(reader)) == BLOCK_FIELDS
        assert [tuple(map(int, row)) for row in reader] == cases
    keys = {(n, ell) for n, _, _, ell, *_ in cases}
    assert len(keys) == len(cases)
    assert keys == {(n, ell) for n in range(4, 65) for ell in range(1, n + 1)}
    assert all(row[-1] == (2 if row[0] <= 4 * row[3] else 3) for row in cases)
    counts = Counter(row[-1] for row in cases)
    return dict(
        nmin=4,
        nmax=64,
        tested=counts[2],
        above=counts[3],
        all=len(cases),
        boundary=sum(n == 4 * ell for n, ell in keys),
        full=sum(ell == n for n, ell in keys),
        excluded5_nodes=small_nonexistence(),
    )


def main():
    """Сопоставляет результаты по семействам с файлом families.json."""
    if not __debug__:
        raise SystemExit("Нужен Python без -O")
    if sys.argv[1:] == ["--blocks-csv"]:
        writer = csv.writer(sys.stdout, lineterminator="\n")
        writer.writerow(BLOCK_FIELDS)
        writer.writerows(block_cases())
        return
    report = dict(cubic=cubic(), cycles=symmetric(), bipartite=bipartite(), block=blocks())
    if "--json" in sys.argv:
        print(json.dumps(report, ensure_ascii=False, indent=2))
    else:
        assert json.loads((ROOT / "results/families.json").read_text()) == report
        print("Сверены все семейства и файл results/families.json.")
        for key, record in report.items():
            print(key, {k: v for k, v in record.items() if not isinstance(v, list)})


if __name__ == "__main__":
    main()
