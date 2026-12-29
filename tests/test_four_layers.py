"""Граница двухшаговой достижимости для четырёх слоёв при L=3."""

from itertools import combinations, permutations

import pytest

from engine import _native
from engine.rules import bound
from engine.verify import check


@pytest.mark.parametrize("k", [4, 6, 8, 10, 12, 16, 30, 48])
def test_four_layers(k):
    """Сверяет точные значения с конструкциями без шагов локального поиска."""
    m, n = k // 2, 2 * k + 3
    wheel = _native.search(n, k, 1, 0, [], [], 0, 0, 0, 42, b"", {"steps": 0})
    chords = wheel["chords"]
    lengths = check(n, k, 1, 0, chords, expected=2)["chord_lengths"]
    assert lengths == {s: n for s in (*range(2, m), m + 1)}

    args = n, k, 4, 3
    cylinder = _native.search(*args, chords, [], 2, 0, 0, 42, b"", {"steps": 0})
    assert cylinder["diameter"] == 3
    assert cylinder["chords"] == chords
    assert all(u % n == v % n for u, v in cylinder["external"])
    check(*args, chords, cylinder["external"], expected=3)
    for h in (None, chords):
        lower, cert = bound(*args, h=h)
        assert lower == 3
        assert any(c["id"] == "four_layers" and c["lb"] == 3 for c in cert)
        assert bound(*args, h=h, disabled=("four_layers",))[0] == 2


@pytest.mark.parametrize("k", [4, 6])
def test_four_layers_exact(k):
    """Оба размера в пределах NW ≤ 64 отсекаются до ветвления только при пороге два."""
    n = 2 * k + 3
    chords = _native.search(n, k, 1, 0, [], [], 0, 0, 0, 42, b"", {"steps": 0})["chords"]
    for ceiling, prune in ((2, True), (2, False), (3, True)):
        enabled = prune and ceiling == 2
        options = {"prune": prune, "nodes": 1}
        out = _native.exact(n, k, 4, 3, chords, ceiling, 500, 1, b"", options)
        assert out["nodes"] == 1 and not out["solutions"]
        assert out["done"] == enabled
        assert out["stats"]["bound"] == int(enabled)


@pytest.mark.parametrize("args", [(10, 4, 4, 3), (11, 4, 4, 4), (11, 4, 2, 3)])
def test_four_layers_scope(args):
    """Не переносит запрет на соседние значения N, L или W."""
    lower, cert = bound(*args)
    assert lower == 2
    assert all(c["id"] != "four_layers" for c in cert)


def test_four_layers_sharp():
    """Реальный пример диаметра два на границе N = 2K+2 с одной инволюцией."""
    chords = [(0, 2), (1, 5), (3, 6), (4, 7)]
    partner = [3, 7, 5, 0, 6, 2, 4, 1]
    edges = [(8 * a + i, 8 * b + j) for a, b in combinations(range(4), 2) for i, j in enumerate(partner)]
    check(8, 3, 1, 0, chords, expected=2)
    check(8, 3, 4, 3, chords, edges, expected=2)
    assert bound(8, 3, 4, 3, h=chords)[0] == 2
    out = _native.exact(8, 3, 4, 3, chords, 2, 500, 1, b"", {"nodes": 1})
    assert not out["done"] and not out["stats"]["bound"]


@pytest.mark.parametrize(
    "n,before,after", [(3, 2, 0), (4, 18, 6), (5, 24, 0), (6, 1120, 120), (7, 1980, 0)]
)
def test_two_detours(n, before, after):
    """Перебирает условия симметрии на перестановках, без предположений о длинах циклов."""

    def symmetric(s, t):
        """Проверяет объединение двух обходов без петель и повторных дуг."""
        for i, j in enumerate(s):
            k = t[i]
            if i in (j, k) or j == k or i not in (s[j], t[j]) or i not in (s[k], t[k]):
                return False
        return True

    derangements = [p for p in permutations(range(n)) if all(i != j for i, j in enumerate(p))]
    inverse = {p: tuple(p.index(i) for i in range(n)) for p in derangements}
    pairs = {p: [q for q in derangements if symmetric(p, q)] for p in derangements}
    count = kept = 0
    for p, pi in inverse.items():
        for q in pairs[p]:
            for r in pairs[pi]:
                count += 1
                via_d = [pi[inverse[r][q[i]]] for i in range(n)]
                kept += symmetric(pi, via_d)
    assert (count, kept) == (before, after)


def test_invalid_degree():
    """Проверка области должна предшествовать выбору шага m+1 при N=2K+3."""
    with pytest.raises(ValueError):
        _native.search(7, 2, 1, 0, [], [], 0, 0, 0, 42, b"", {"steps": 0})
    with pytest.raises(ValueError):
        _native.exact(7, 2, 4, 3, [], 2, 500, 1, b"", {"nodes": 1})


def _one_node(n, k, w, h, reject):
    """Отмечает отсечение по границе до первой ветви для H при L=1."""
    for threshold, prune in ((3, True), (3, False), (4, True)):
        options = {"prune": prune, "nodes": 1}
        out = _native.exact(n, k, w, 1, h, threshold, 500, 1, b"", options)
        expected = reject and prune and threshold == 3
        assert out["nodes"] == 1 and out["done"] == expected
        assert out["stats"]["bound"] == int(expected)


@pytest.mark.parametrize("w", [4, 5])
def test_near_capacity(w):
    """Сравнивает все размеры в нативном переборе при K=2W−4 и W=4,5."""
    k = 2 * w - 4
    for n in range(2 * w - 2, 64 // w + 1):
        if n * w % 2:
            continue
        h = _native.search(n, k, 1, 0, [], [], 0, 0, 0, 42, b"", {"steps": 0})["chords"]
        reject = n not in (2 * w - 2, 2 * w - 1, 3 * (w - 1)) and (w, n) != (4, 8)
        lb, cert = bound(n, k, w, 1, h=h)
        assert lb == 3 + reject
        assert any(row["id"] == "near_capacity" for row in cert) == reject
        _one_node(n, k, w, h, reject)


@pytest.mark.parametrize("w", [4, 5, 6, 7, 8, 9, 12, 16, 21])
def test_split_bound(w):
    """Условие о разрезах зависит от диаметра основания и допускает W=5."""
    n, k = 4 * (w - 1), 2 * w - 4
    h = _native.search(n, k, 1, 0, [], [], 0, 0, 0, 42, b"", {"steps": 0})["chords"]
    if w != 5:
        check(n, k, 1, 0, h, expected=2)
    assert bound(n, k, w, 1, cap=2)[0] == 3 + (w != 5)
    assert bound(n, k, w, 1, h=h)[0] == 3 + (w != 5)
    assert bound(n, k, w, 1)[0] == 3


def test_split_scope():
    """Для произвольного неоптимального основания применять условие нельзя."""
    h = [(i, (i + 2) % 12) for i in range(12)]
    check(12, 4, 1, 0, h, expected=3)
    assert bound(12, 4, 4, 1, h=h)[0] == 3
    _one_node(12, 4, 4, h, False)


def test_two_extra_vertices():
    """Исключение W=4, N=2W достижимо на основании диаметра два."""
    h = [(0, 3), (0, 5), (1, 5), (1, 7), (2, 4), (2, 6), (3, 6), (4, 7)]
    edges = [
        (2, 8),
        (0, 10),
        (4, 20),
        (6, 22),
        (1, 17),
        (5, 28),
        (7, 30),
        (3, 25),
        (12, 21),
        (14, 23),
        (9, 19),
        (13, 29),
        (15, 31),
        (11, 27),
        (18, 24),
        (16, 26),
    ]
    check(8, 4, 1, 0, h, expected=2)
    check(8, 4, 4, 1, h, edges, expected=3)
    assert bound(8, 4, 4, 1, h=h)[0] == 3
    _one_node(8, 4, 4, h, False)


def test_doubled_triples():
    """Отклоняет C4+C6, сохраняя один цикл C10, хотя все длины чётны."""
    for cycles in (((0, 2, 4, 6), (1, 8, 3, 5, 7, 9)), ((0, 2, 4, 6, 8, 5, 3, 1, 9, 7),)):
        missing = {tuple(sorted((c[i - 1], u))) for c in cycles for i, u in enumerate(c)}
        h = [(i, j) for i, j in combinations(range(10), 2) if 1 < j - i < 9 and (i, j) not in missing]
        assert bound(10, 7, 6, 1, h=h)[0] == 2 + len(cycles)
        _one_node(10, 7, 6, h, len(cycles) > 1)
