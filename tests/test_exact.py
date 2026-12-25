"""Небольшие контрольные области для P и R_H. Внешний эталон написан на Python."""

import itertools as it
import random

import pytest

from engine import _native as ext

## Дополнение выделенного цикла до полного графа порядка четыре.
K4 = [(0, 2), (1, 3)]


def edge(u, v):
    """Упорядочивает пару номеров вершин.

    @param u Первый конец ребра.
    @param v Второй конец ребра.
    """
    return min(u, v), max(u, v)


def canon_brute(n, w, edges):
    """Находит минимальный образ полным перебором группы симметрий.

    @param n Число вершин в колесе.
    @param w Число одинаковых слоёв.
    @param edges Неориентированные рёбра в нумерации с нуля.
    """
    if w == 1:
        maps = [tuple((r + sign * i) % n for i in range(n)) for sign in (-1, 1) for r in range(n)]
    else:
        maps = (tuple(a * n + i for a in perm for i in range(n)) for perm in it.permutations(range(w)))
    images = [tuple(sorted(edge(p[u], p[v]) for u, v in edges)) for p in maps]
    best = min(images)
    return best, len(set(images)), images.count(best)


def wheel_brute(n, k):
    """Перебирает допустимые хорды без отсечений нативного ядра.

    @param n Число вершин в колесе.
    @param k Степень вершины внутри колеса.
    """
    cycle = {edge(i, (i + 1) % n) for i in range(n)}
    domain = set(it.combinations(range(n), 2)) - cycle
    chords = set()
    result = {}
    labeled = 0

    def close_next(i):
        """Закрывает остаточную квоту очередной вершины."""
        nonlocal labeled
        if i == n:
            key = canon_brute(n, 1, chords)[0]
            labeled += 1
            if key not in result:
                d = [
                    [0 if x == y else 1 if edge(x, y) in cycle | chords else n for y in range(n)]
                    for x in range(n)
                ]
                for z, x, y in it.product(range(n), repeat=3):
                    d[x][y] = min(d[x][y], d[x][z] + d[z][y])
                result[key] = max(map(max, d))
            return
        need = k - 2 - sum(i in e for e in chords)
        if need >= 0:
            for subset in it.combinations([e for e in domain if e[0] == i], need):
                chords.update(subset)
                close_next(i + 1)
                chords.difference_update(subset)

    close_next(0)
    return result, labeled


def collect(problem, ceiling=64, limit=5000, **options):
    """Собирает результаты последовательных запусков точного поиска.

    @param problem Набор параметров задачи для точного поиска.
    @param ceiling Предел диаметра в точном поиске.
    @param limit Максимальное число возвращаемых строк.
    @param options Настройки запуска.
    """
    state = b""
    items = []
    nodes = leaves = 0
    for _ in range(100_000):
        result = ext.exact(*problem, ceiling, 500, limit, state, options)
        assert 0 < result["nodes"] <= (options.get("nodes") or 10**12)
        assert len(result["solutions"]) <= limit
        assert result["done"] == (not result["state"])
        nodes += result["nodes"]
        leaves += result["leaves"]
        items.extend((d, tuple(es)) for d, es in result["solutions"])
        if result["done"]:
            assert len(items) == len(set(items))
            return items, nodes, leaves
        assert result["state"] != state
        state = result["state"]
    raise AssertionError("Тестовая область не закрылась")


def as_minimum(items):
    """Отбирает все решения с наименьшим найденным диаметром.

    @param items Последовательность пар имён и значений.
    """
    return {e: d for d, e in items if d == min(t for t, _ in items)}


@pytest.mark.parametrize("n,k", [(n, k) for n in range(4, 9) for k in range(3, n) if n * k % 2 == 0])
def test_wheel_exhaustive(n, k):
    """Сравнивает нативный поиск с прямым перебором колёс.

    @param n Число вершин в колесе.
    @param k Степень вершины внутри колеса.
    """
    problem = n, k, 1, 0, []
    expected, labeled = wheel_brute(n, k)
    all_classes, _, _ = collect(problem, all=True)
    assert {e: d for d, e in all_classes} == expected
    count = ext.burnside(*problem)
    assert (count["labeled"], count["classes"]) == (labeled, len(expected))
    assert sum(ext.symmetry_info(n, 1, e)["orbit"] for e in expected) == labeled
    for opt in ({}, {"anchor": False}, {"symmetry": False, "prune": False}):
        reported, _, _ = collect(problem, **opt)
        assert as_minimum(reported) == {e: d for e, d in expected.items() if d == min(expected.values())}


def test_n8_reference():
    """Сверяет контрольные классы на восьми вершинах."""
    p = 8, 3, 1, 0, []
    items, _, _ = collect(p)
    assert ext.burnside(*p)["fixed"] == [31, 1, 3, 1, 15, 1, 3, 1] + [5, 9] * 4
    assert ext.burnside(*p, 2)["labeled"] == 13
    assert sorted(ext.symmetry_info(8, 1, e)["orbit"] for d, e in items if d == 2) == [1, 4, 8]


@pytest.mark.parametrize(
    "w,l,classes,labeled,d",
    [
        (2, 1, 17, 24, 2),
        (3, 1, 292, 1728, 3),
        (2, 2, 54, 90, 2),
        (2, 3, 17, 24, 2),
        (2, 4, 1, 1, 1),
    ],
)
def test_k4_cylinder(w, l, classes, labeled, d):
    """Сравнивает диаметр и число классов для слоёв из полных графов порядка четыре.

    @param w Число одинаковых слоёв.
    @param l Внешняя степень вершины в цилиндре.
    @param classes Ожидаемое число классов.
    @param labeled Число решений с различимыми метками.
    @param d Диаметр графа.
    """
    p = 4, 3, w, l, K4
    items, _, _ = collect(p, all=True)
    assert {t for t, _ in items} == {d}
    assert len(items) == classes
    brute, _, leaves = collect(p, symmetry=False, prune=False, all=True)
    assert set(items) == set(brute)
    assert leaves == labeled
    fixed = ext.burnside(*p, d)
    assert fixed["labeled"] == labeled
    assert fixed["classes"] == classes
    orbit_sum = 0
    for _, e in items:
        check = ext.symmetry_info(4, w, e)
        best, orbit, stabilizer = canon_brute(4, w, e)
        assert tuple(check["canonical"]) == e == best
        assert (check["orbit"], check["stabilizer"]) == (orbit, stabilizer)
        orbit_sum += orbit
    assert orbit_sum == labeled


@pytest.mark.parametrize("n", [10, 14])
def test_complement(n):
    """Проверяет переход к дополнению множества рёбер.

    @param n Число вершин в колесе.
    """
    p = n, 3, 1, 0, []
    q = n, n - 2, 1, 0, []
    sparse, _, _ = collect(p, all=True)
    dense, _, _ = collect(q, all=True)
    assert min(d for d, _ in sparse) == 3
    assert {d for d, _ in dense} == {2}
    assert len(sparse) == len(dense) == ext.burnside(*p)["classes"]
    assert not collect(p, ceiling=2)[0]


def test_wheel_selection_changes_cylinder():
    """Проверяет разные локальные минимумы у двух оптимальных колёс."""
    wheels, _, _ = collect((6, 3, 1, 0, []))
    assert len(wheels) == 2
    diameters = []
    for _, h in wheels:
        p = 6, 3, 2, 1, h
        items, _, _ = collect(p)
        d = min(t for t, _ in items)
        diameters.append(d)
        assert len(as_minimum(items)) == ext.burnside(*p, d)["classes"]
    assert sorted(diameters) == [2, 3]


@pytest.mark.parametrize(
    "p",
    [
        (8, 3, 1, 0, []),
        (8, 4, 1, 0, []),
        (4, 3, 2, 2, K4),
        (4, 3, 3, 1, K4),
    ],
)
def test_checkpoint_each_node(p):
    """Сверяет непрерывный обход с остановкой после каждого узла.

    @param p Параметры обхода с контрольной точкой.
    """
    whole = collect(p, all=True)
    split = collect(p, nodes=1, limit=1, all=True)
    assert whole == split


def test_checkpoint_lower_threshold_and_integrity():
    """Проверяет уменьшение порога и контроль целостности продолжения."""
    p = 10, 4, 1, 0, []
    raw = ext.exact(*p, 5, 800, 1, b"", {"all": True})
    state = raw["state"]
    assert state
    with pytest.raises(ValueError):
        ext.exact(*p, 6, 800, 1, state, {"all": True})
    with pytest.raises(ValueError):
        ext.exact(*p, 4, 800, 1, state[:-1], {"all": True})
    with pytest.raises(ValueError):
        ext.exact(*p, 4, 800, 1, state, {"all": True, "anchor": False})
    second = ext.exact(*p, 2, 5000, 5000, state, {"all": True})
    assert second["done"]
    got = [(d, tuple(e)) for d, e in raw["solutions"] + second["solutions"] if d <= 2]
    assert got == collect(p, ceiling=2, all=True)[0]


def test_generic_canonical_forms():
    """Сопоставляет канонические формы с прямым действием группы."""
    rng = random.Random(68151)
    for w in range(2, 7):
        n = 4
        domain = [(u, v) for u, v in it.combinations(range(n * w), 2) if u // n != v // n]
        for prob in [0, 0.06, 0.13, 0.25, 0.4, 0.5, 0.75, 0.95, 1]:
            e = [pair for pair in domain if rng.random() < prob]
            rng.shuffle(e)
            best, orbit, stabilizer = canon_brute(n, w, e)
            info = ext.symmetry_info(n, w, e)
            assert tuple(info["canonical"]) == tuple(ext.canon(n, w, e)) == best
            assert (info["orbit"], info["stabilizer"]) == (orbit, stabilizer)


def test_64_bit_boundary():
    """Проверяет работу масок на предельном порядке 64."""
    for p in [(64, 63, 1, 0, []), (4, 3, 16, 60, K4)]:
        items, _, _ = collect(p)
        assert [d for d, _ in items] == [1]
    result = ext.exact(64, 3, 1, 0, [], 2, 1, 1)
    assert result["done"] and not result["solutions"] and result["stats"]["bound"]


@pytest.mark.parametrize(
    "p",
    [
        (7, 3, 1, 0, []),
        (5, 4, 3, 1, [(0, 2), (0, 3), (1, 3), (1, 4), (2, 4)]),
        (4, 3, 2, 1, [(0, 2)]),
        (4, 3, 2, 1, [(0, 2), (2, 0)]),
        (4, 3, 2, 1, [(0, 1), (2, 3)]),
        (4, 3, 2, 1, [(0, 0), (1, 3)]),
        (4, 3, 2, 1, [(0, 4), (1, 3)]),
        (4, 3, 2, 5, K4),
        (4, 3, 17, 1, K4),
    ],
)
def test_invalid(p):
    """Проверяет отказ при недопустимой постановке задачи.

    @param p Недопустимая комбинация параметров.
    """
    with pytest.raises(ValueError):
        ext.exact(*p, 5, 10, 1)


@pytest.mark.parametrize("n,k", [(4, 3), (8, 3), (8, 4), (9, 4), (10, 4), (10, 8), (10, 9)])
@pytest.mark.parametrize("all_classes", [False, True])
def test_anchor_partition(n, k, all_classes):
    """Сверяет объединение разбиений по длиннейшей хорде с полным обходом.

    @param n Число вершин в колесе.
    @param k Степень вершины внутри колеса.
    @param all_classes Перечислять также неоптимальные классы.
    """
    problem = n, k, 1, 0, []
    whole, _, _ = collect(problem, all=all_classes)
    union = []
    for length in range((k + 1) // 2, n // 2 + 1):
        part, _, _ = collect(problem, limit=11, nodes=13, all=all_classes, anchor_length=length)
        assert all(max(min(v - u, n - v + u) for u, v in e) == length for d, e in part)
        assert set(part).isdisjoint(union)
        union.extend(part)
    if all_classes:
        assert set(union) == set(whole)
    else:
        assert as_minimum(union) == as_minimum(whole)


def test_checkpoint_anchor_partition():
    """Проверяет сохранение номера разбиения в контрольной точке."""
    p = 8, 3, 1, 0, []
    # EX01 получен до появления параметра anchor_length.
    legacy = bytes.fromhex("455830310408080602006b9e3be5216d61e9")
    old = ext.exact(*p, 8, 100, 10, b"", {"nodes": 3, "all": True})
    assert old["state"] == legacy
    end = ext.exact(*p, 8, 100, 10, legacy, {"all": True, "anchor_length": 0})
    assert end["done"] and len(old["solutions"] + end["solutions"]) == 7
    branch = ext.exact(*p, 8, 100, 10, b"", {"all": True, "nodes": 1, "anchor_length": 4})
    assert not branch["done"] and branch["stats"]["anchor_length"] == 4
    for state, length in [(legacy, 4), (branch["state"], 3), (branch["state"], 0)]:
        with pytest.raises(ValueError):
            ext.exact(*p, 8, 100, 10, state, {"all": True, "anchor_length": length})
    for opt in (
        {"anchor_length": -1},
        {"anchor_length": 1},
        {"anchor_length": 5},
        {"anchor_length": 2, "symmetry": False},
        {"anchor_length": 2, "anchor": False},
    ):
        with pytest.raises(ValueError):
            ext.exact(*p, 8, 100, 10, b"", opt)
    with pytest.raises(ValueError):
        ext.exact(4, 3, 2, 1, K4, 8, 100, 10, b"", {"anchor_length": 2})
    # Пустую ветвь тоже необходимо закрыть. У остальных длин есть решения.
    empty = ext.exact(10, 3, 1, 0, [], 3, 100, 100, b"", {"anchor_length": 2})
    assert empty["done"] and not empty["solutions"]
