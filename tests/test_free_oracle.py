"""Независимый перебор малых графов из §1.2–1.3, с подсчётом размеченных вариантов."""

from collections import Counter
from functools import cache, reduce
from itertools import chain, combinations, permutations
from operator import and_
from time import monotonic

import networkx as nx
import pytest


def _factors(size, host, quota):
    """Каждый фактор ровно один раз, по соседям с большим номером."""
    rows = [[] for _ in range(size)]
    for x, y in host:
        rows[x].append((x, y))
    need = [quota] * size

    def choose(x):
        if x == size:
            yield ()
            return
        for picked in combinations((e for e in rows[x] if need[e[1]]), need[x]):
            for _, y in picked:
                need[y] -= 1
            for tail in choose(x + 1):
                yield picked + tail
            for _, y in picked:
                need[y] += 1

    yield from choose(0)


@cache
def _options(size, width, quota):
    """Бит i у ребра означает его наличие в i-м варианте добавленных связей."""
    # width=0 для хорд, иначе это размер одной копии основания.
    pairs = combinations(range(size), 2)
    if width:
        host = [(x, y) for x, y in pairs if x // width != y // width]
    else:
        host = [(x, y) for x, y in pairs if y - x not in (1, size - 1)]
    degree = 2 * len(host) // size
    d = min(quota, degree - quota)
    if size == 2 * width and d == 1:
        choices = [tuple(enumerate(p)) for p in permutations(range(width, size))]
    else:
        choices = list(_factors(size, host, d))
    bits = {edge: bytearray((len(choices) + 7) // 8) for edge in host}
    for i, choice in enumerate(choices):
        for edge in choice:
            bits[edge][i // 8] |= 1 << (i % 8)
    full = (1 << len(choices)) - 1
    # Для плотного графа перебраны отсутствующие рёбра разрешённых пар.
    invert = full if d != quota else 0
    return full, {e: int.from_bytes(b, "little") ^ invert for e, b in bits.items()}


def _diameters(size, full, edges):
    """Одновременно расширяем множества достижимых пар во всех вариантах."""
    reach = [[full if x == y else 0 for x in range(size)] for y in range(size)]
    # reach[x][a] отмечает графы с путём x -> a в пределах текущего радиуса.
    for distance in range(1, size):
        new = [row[:] for row in reach]
        for (x, y), mask in edges.items():
            for a in range(size):
                new[x][a] |= reach[y][a] & mask
                new[y][a] |= reach[x][a] & mask
        done = reduce(and_, chain.from_iterable(new))
        if done:
            # Все пары достигнуты впервые, значит, это точный диаметр.
            yield distance, done
            full ^= done
            if not full:
                return
        if new == reach:
            return  # Оставшиеся графы несвязны.
        reach = [[x & full for x in row] for row in new]


def _combine(valid, fixed, full, extra):
    """Все связные основания любого диаметра, с одинаковой разметкой копий."""
    if full == 1:
        # При единственном дополнении можно обработать все основания вместе.
        yield valid, fixed | {e: valid for e, b in extra.items() if b}
        return
    while valid:
        bit = valid & -valid
        yield full, {e: full for e, b in fixed.items() if b & bit} | extra
        valid ^= bit


@cache
def _oracle(n, k, w=1, links=0, c=1, m=0):
    """Число допустимых графов каждого диаметра без сокращения по симметриям."""
    levels = [(n, 0, k - 2)]
    if w > 1:
        levels.append((n * w, n, links))
    if c > 1:
        levels.append((n * w * c, n * w, m))
    cycle = {(i, i + 1): 1 for i in range(n - 1)} | {(0, n - 1): 1}
    bases = [(1, cycle)]
    hist = Counter()
    for size, width, quota in levels:
        full, extra = _options(size, width, quota)
        extended = []
        for valid, base in bases:
            fixed = {(x + j, y + j): b for j in range(0, size, width or n) for (x, y), b in base.items()}
            for mask, edges in _combine(valid, fixed, full, extra):
                for diameter, connected in _diameters(size, mask, edges):
                    if size == levels[-1][0]:
                        hist[diameter] += connected.bit_count()
                    else:
                        extended.append((connected, edges))
        bases = extended
    return hist


# (параметры, число размеченных графов по диаметру).
CASES = [
    ((4, 3), {1: 1}),
    ((7, 4), {2: 30}),
    ((8, 3), {2: 13, 3: 18}),
    ((10, 3), {3: 268, 4: 25}),
    ((4, 3, 2, 4), {1: 1}),
    ((4, 3, 3, 1), {3: 1_728}),
    ((6, 3, 2, 1), {2: 108, 3: 2_772}),
    ((8, 3, 2, 1), {3: 1_236_752, 4: 13_168}),
    ((4, 3, 2, 1, 2, 1), {2: 3_456, 3: 964_224}),
    ((4, 3, 2, 1, 2, 7), {2: 967_680}),
    ((4, 3, 2, 4, 2, 8), {1: 1}),
    ((4, 3, 2, 1, 3, 16), {2: 24}),
    # Минимум блока ниже минимума цилиндра.
    ((4, 3, 3, 1, 2, 12), {2: 1_728}),
    # Из 31 колеса 18 неоптимальны. Они также допустимы в блоке.
    ((8, 3, 2, 8, 2, 16), {2: 31}),
    # Из 2880 цилиндров только 108 имеют диаметр два.
    ((6, 3, 2, 1, 2, 12), {2: 2_880}),
]


@pytest.mark.parametrize(("params", "expected"), CASES)
def test_diameter_counts(params, expected):
    assert _oracle(*params) == expected


def test_disconnected_cylinder_is_not_a_base():
    # Четыре K4 и внешняя степень 1. Первый вариант связывает слои попарно,
    # второй соединяет их по кругу. Только второй можно копировать в блоке.
    edges = {(x, y): 3 for x, y in combinations(range(16), 2) if x // 4 == y // 4}
    for x in range(16):
        if x // 4 % 2 == 0:
            edges[x, x + 4] = 1
        if x % 4 < 2:
            edges[x, (x + 6) % 16] = 2
    assert list(_diameters(16, 3, edges)) == [(4, 2)]


def _check_edges(p, edges, target):
    """Проверка разметки, циклов, квот и связности каждого основания по свидетелю."""
    graph = nx.Graph(edges)
    assert set(graph) == set(range(p.size))
    assert nx.number_of_selfloops(graph) == 0
    assert graph.number_of_edges() == len(edges)
    assert nx.diameter(graph) == target
    assert all(graph.has_edge(i, (i + 1) % p.n) for i in range(p.n))
    for size, degree in ((p.n, p.k), (p.n * p.w, p.k + p.l), (p.size, p.degree)):
        base = graph.subgraph(range(size))
        assert nx.is_connected(base)
        assert all(d == degree for _, d in base.degree)
        for offset in range(size, p.size, size):
            copy = graph.subgraph(range(offset, offset + size))
            assert copy.number_of_edges() == base.number_of_edges()
            assert all(copy.has_edge(x + offset, y + offset) for x, y in base.edges)


@pytest.mark.parametrize("params", [p for p, _ in CASES])
def test_decision_matches_oracle(params):
    from engine.free_model import Spec
    from engine.free_sat import decide

    p = Spec(*params)
    target = min(_oracle(*params))
    if target > 1:
        status, _, reason = decide(p, target - 1, monotonic() + 5)
        assert status == "UNSAT", reason
    status, edges, reason = decide(p, target, monotonic() + 5)
    assert status == "SAT", reason
    _check_edges(p, edges, target)


@pytest.mark.parametrize("params", [p for p, _ in CASES])
def test_minimum_matches_oracle(params):
    from engine.free_minimum import minimize
    from engine.free_model import Spec

    p = Spec(*params)
    assert (p.stage, p.size, p.degree) == (len(params) // 2, p.n * p.w * p.c, p.k + p.l + p.m)
    assert minimize(p, seconds=5)["minimum"] == min(_oracle(*params))
