"""Свободный минимум блока. Локальные запреты для одного G здесь неприменимы."""

from itertools import combinations

import pytest

from engine.free_block import block_bounds
from engine.free_model import Spec


def interval(*params):
    p = Spec(*params)
    bounds = block_bounds(p)
    assert all(x.reason for x in bounds)
    lo = max((x.lo for x in bounds if x.lo is not None), default=1)
    hi = min((x.hi for x in bounds if x.hi is not None), default=p.size - 1)
    assert lo <= hi
    return lo, hi


def test_reach():
    # P=Q=5, каждое оценку 6 проходит, а сумма нет.
    assert interval(4, 3, 4, 1, 3, 3) == (3, 3)
    # P=0 и Q=9≤20. Только возврат при C=2 исключает диаметр два.
    assert interval(128, 33, 3, 4, 2, 5) == (3, 3)
    # P=Q=0, но разрез из одного слоя слишком мал даже при неполном H.
    assert interval(12, 10, 2, 2, 2, 1)[0] == 3


def test_two_full_layers():
    counts = {2: 0, 3: 0}
    for n in range(4, 65):
        for l in range(1, n + 1):
            d = 2 if n <= 4 * l else 3
            assert interval(n, n - 1, 2, l, 2, 1) == (d, d)
            counts[d] += 1
    assert counts == {2: 1594, 3: 480}
    # При M>1 оценка через один разрез и его образ неприменима.
    assert interval(5, 4, 2, 1, 2, 2)[0] < 3
    assert interval(5, 4, 2, 5, 3, 20) == (1, 1)


@pytest.mark.parametrize(
    "n,critical", [(4, 2), (6, 3), (8, 3), (10, 4), (12, 4), (16, 5), (24, 6), (36, 7), (48, 8)]
)
def test_three_full_layers(n, critical):
    for m in (1, critical - 1, critical, 3 * n):
        d = 2 if m >= critical else 3
        assert interval(n, n - 1, 3, 1, 2, m) == (d, d)


def test_partial_threshold_and_integer_rounding():
    for q in (4, 5, 10**40, 10**40 + 1):
        peak = q * q - (q % 2)
        assert interval(peak, peak - 1, 3, 1, 2, q) == (3, 3)
        n = peak - 2
        assert interval(n, n - 1, 3, 1, 2, q - 1) == (3, 3)
        # §4.3, теорема 4.7: при δ=1 и ⌊q/2⌋≥3 известна точная квота.
        assert interval(n, n - 1, 3, 1, 2, q) == ((3, 3) if q >= 6 else (2, 3))
        assert interval(n, n - 1, 3, 1, 2, q + 1) == (2, 2)


def test_switches_are_an_existence_result():
    # В §4.4 исходный цилиндр имеет локальный минимум 3, общий равен 2.
    assert interval(8, 4, 2, 4, 2, 1) == (2, 2)
    for l in range(40, 46):
        assert interval(16, 8, 6, l, 2, 1) == (2, 2)
    # При u=2 и h=4 возможен также крайний случай a+2b=h.
    assert interval(8, 5, 4, 13, 2, 1) == (2, 2)
    # Нечётные u и s при b>0 и нечётное s(a−1) не входят в теорему.
    for p in (Spec(12, 6, 6, 31, 2, 1), Spec(12, 7, 4, 18, 2, 1)):
        assert all("§4.5" not in x.reason for x in block_bounds(p))


def test_joint_thresholds():
    for n, k in ((288, 73), (128, 33)):
        for l in range(1, 7):
            for m in range(1, 7):
                if n == 128 and l >= 5 and m == 5:
                    # Здесь Q=0. В отличие от L=4 полного вывода нет.
                    lo, hi = interval(n, k, 3, l, 2, m)
                    assert lo < 3 and hi == 3
                    continue
                d = 2 if l >= 4 and m >= 6 else 3
                assert interval(n, k, 3, l, 2, m) == (d, d)
    assert interval(128, 33, 3, 3, 2, 7) == (3, 3)
    # s=31<6b−4. Не приписываем существование такой конструкции.
    assert interval(124, 32, 3, 4, 2, 5)[1] > 3


def test_below_threshold_does_not_forbid_two():
    assert interval(16, 8, 2, 16, 2, 1) == (2, 2)
    # P=Q=0, M<b и s=6b−4, одна верхняя оценка не доказывает минимум 3.
    lo, hi = interval(16, 8, 2, 10, 2, 1)
    assert lo < 3 and hi == 3


def diameter(graph):
    result = 0
    for start in range(len(graph)):
        seen, frontier = {start}, {start}
        d = 0
        while len(seen) < len(graph):
            frontier = {y for x in frontier for y in graph[x]} - seen
            assert frontier
            seen.update(frontier)
            d += 1
        result = max(result, d)
    return result


def example(n, k, w, l, c, match, inside):
    """Проверка между всеми парами копий прямым построением при M=C−1."""
    size = n * w
    graph = [set() for _ in range(c * size)]

    def edge(x, y):
        assert y not in graph[x] and x != y
        graph[x].add(y)
        graph[y].add(x)

    for i in range(c):
        for x, y in combinations(range(size), 2):
            if inside(x, y):
                edge(i * size + x, i * size + y)
        for j in range(i):
            for x in range(size):
                edge(i * size + x, j * size + match(x))
    for x, row in enumerate(graph):
        assert sum(y // n == x // n for y in row) == k
        assert sum(y // size != x // size for y in row) == c - 1
        assert len(row) == k + l + c - 1
    lo, hi = interval(n, k, w, l, c, c - 1)
    assert lo <= diameter(graph) == hi


def test_layer_transposition():
    # Четыре полных колеса. Диагональные вершины соединены в пары.
    def transpose(x):
        return 4 * (x % 4) + x // 4

    def inside(x, y):
        return x // 4 == y // 4 or (transpose(x) == y if transpose(x) != x else y == (x ^ 5))

    example(4, 3, 4, 1, 3, transpose, inside)


def test_clique_swap():
    # Колесо из двух клик по пять вершин и двух паросочетаний.
    def swap(x):
        return (x // 5 % 2) * 10 + (x // 10) * 5 + x % 5

    def inside(x, y):
        return x // 10 != y // 10 or x // 5 == y // 5 or (y - x) % 5 < 2

    example(10, 6, 2, 10, 4, swap, inside)


def test_switched_template_in_three_copies():
    # §4.4. Для каждой пары копий используем результат двух переключений.
    def partner(x):
        layer, pos = divmod(x, 8)
        pair, r = divmod(pos, 2)
        return 8 * (layer ^ (pair // 2)) + 2 * ((pair + 1) % 4) + r

    def inside(x, y):
        i, j = (x // 2) % 4, (y // 2) % 4
        if x // 8 == y // 8:
            return (i, j) in {(0, 0), (2, 2), (0, 1), (1, 3), (2, 3)} or (
                (i, j) == (0, 2) and x % 2 == y % 2
            )
        if i % 2 == j % 2 == 1 and x % 2 != y % 2:
            return i != j
        return i // 2 == j // 2

    example(8, 4, 2, 4, 3, partner, inside)


def test_full_layers_without_divisibility():
    # NL=W−1 без N≥W. Нечётные NW и NWC, M<C−1 во втором случае.
    assert interval(4, 3, 5, 1, 3, 3) == (3, 3)
    assert interval(7, 6, 3, 2, 5, 2) == (3, 3)
    # При меньших квотах нельзя сослаться на наличие ребра для каждой пары.
    assert interval(4, 3, 6, 1, 3, 3)[1] > 3
    assert interval(5, 4, 3, 2, 5, 2)[1] > 3


def test_matching_across_all_wheels():
    assert interval(9, 4, 3, 2, 3, 6) == (2, 2)
    assert interval(7, 4, 3, 4, 4, 10) == (2, 2)
    assert interval(8, 4, 3, 2, 3, 7) == (2, 2)


def test_missing_wheel_cut_and_cylinder_cut():
    # P=Q=0. В образе разреза нужно хотя бы три части.
    assert interval(12, 11, 3, 7, 2, 1) == (3, 3)
    assert interval(12, 11, 3, 8, 2, 1)[0] < 3
    assert interval(4, 3, 2, 1, 10, 1)[0] == 4
    assert interval(4, 3, 2, 1, 9, 1)[0] < 4


def test_three_cylinder_quotas():
    # N=16 достигает ёмкости посредников, C>2 не допускает насыщения.
    assert interval(16, 15, 3, 1, 3, 4) == (3, 3)
    assert interval(16, 8, 3, 1, 3, 4)[0] == 3
    assert interval(36, 35, 3, 1, 4, 13) == (2, 2)
    assert interval(36, 35, 3, 1, 5, 20) == (2, 2)
    assert interval(36, 35, 3, 1, 4, 12)[1] != 2


def test_clique_shift_three_layers():
    # Цикл с хордами длины два, три клики по три вершины.
    def shift(x):
        layer, local = divmod(x, 9)
        return 9 * ((layer + local // 3) % 3) + local

    def inside(x, y):
        return x // 9 != y // 9 or min((x - y) % 9, (y - x) % 9) <= 2

    example(9, 4, 3, 18, 3, shift, inside)


@pytest.mark.parametrize(
    "args,expected",
    [
        ((4, 3, 3, 2, 2, 2), 2),
        ((10, 3, 2, 2, 2, 5), 2),
        ((13, 4, 2, 4, 2, 7), 2),
        ((4, 3, 3, 4, 3, 5), 2),  # нечётные число копий и остаток
        ((4, 3, 4, 1, 2, 5), 2),
        ((5, 4, 4, 1, 2, 7), 2),  # нечётное колесо и L=1
        ((4, 3, 3, 4, 3, 1), 3),
        ((4, 3, 2, 2, 6, 2), 3),
        ((5, 4, 3, 6, 4, 1), 3),
        ((4, 3, 2, 3, 8, 3), 3),
    ],
)
def test_block_template_against_bfs(args, expected):
    from engine.free_block import block_template
    from engine.free_witness import check_graph

    p = Spec(*args)
    edges = block_template(p)
    assert edges is not None
    graph = [set() for _ in range(p.size)]
    for x, y in edges:
        assert 0 <= x < y < p.size and y not in graph[x]
        graph[x].add(y)
        graph[y].add(x)
    assert diameter(graph) == expected
    assert check_graph(p, edges) == expected
    assert interval(*args) == (expected, expected)


def test_closed_formula_beyond_small_template():
    from engine.free_block import _covering_shifts, block_template
    from engine.free_witness import check_graph

    # P=64. Все чётные сдвиги и единица дают 33 паросочетания.
    # При M=67 оставшийся сдвиг 63 используется только на чётных метках.
    n, w, c = 16, 4, 3
    span = n * w
    base = []
    for layer in range(w):
        s = layer * n
        base += [(s + x, s + (x + 1) % n) for x in range(n)]
        base += [(s + x, s + x + n // 2) for x in range(n // 2)]
    for i, j in combinations(range(w), 2):
        base += [(i * n + x, j * n + x) for x in range(n)]
    for m in (66, 67):
        p = Spec(n, 3, w, 3, c, m)
        edges = [(i * span + x, i * span + y) for i in range(c) for x, y in base]
        for i in range(c):
            j = (i + 1) % c
            for x in range(span):
                shifts = [1, *range(0, span, 2)]
                if m == 67 and x % 2 == 0:
                    shifts.append(63)
                edges.extend((i * span + x, j * span + (x + t) % span) for t in shifts)
        assert _covering_shifts(p)
        assert block_template(p) is None
        assert check_graph(p, edges) == 2
        assert interval(n, 3, w, 3, c, m) == (2, 2)
    assert not _covering_shifts(Spec(n, 3, w, 3, c, 65))


def test_covering_shifts_integer_rounding_and_giant_inputs():
    from engine.free_block import _covering_shifts, block_template

    for n in range(4, 90):
        for w in range(2, 8):
            size = n * w
            d = min(n, int(size**0.5))
            marks = set(range(d)) | set(range(d - 1, size, d))
            assert len(marks) == d - 1 + size // d
            assert len({(i - j) % size for i in marks for j in marks}) == size
            assert _covering_shifts(Spec(n, n - 1, w, w - 1, 2, len(marks)))
    large = Spec(10**30, 3, 4, 1, 2, 2 * 10**30 + 1)
    assert block_template(large) is None
    assert _covering_shifts(large)
