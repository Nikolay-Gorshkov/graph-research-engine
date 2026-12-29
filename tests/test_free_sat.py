"""Проверка порогов при свободных основаниях без доверия декодеру SAT."""

from collections import Counter, deque
from itertools import combinations
from time import monotonic

import pytest
from pysat.solvers import Solver

from engine import free_sat
from engine.free_model import Spec
from engine.free_sat import decide


def _diameter(edges, size):
    adj = [set() for _ in range(size)]
    for i, j in edges:
        assert 0 <= i < j < size
        adj[i].add(j)
        adj[j].add(i)
    result = 0
    for start in range(size):
        queue = deque([start])
        dist = {start: 0}
        while queue:
            i = queue.popleft()
            for j in adj[i]:
                if j not in dist:
                    dist[j] = dist[i] + 1
                    queue.append(j)
        assert len(dist) == size
        result = max(result, max(dist.values()))
    return result


def _check(p, edges, target):
    assert edges == sorted(set(edges))
    assert _diameter(edges, p.size) <= target
    n, nw = p.n, p.n * p.w
    wheel, cylinder = set(), set()
    for size, base, copies, quota in [(n, 1, p.w * p.c, p.k), (nw, n, p.c, p.l)]:
        common = None
        for copy in range(copies):
            start = copy * size
            pairs = {(i - start, j - start) for i, j in edges if start <= i < j < start + size}
            if common is not None:
                assert common == pairs
            common = pairs
            if size == n and base == 1:
                wheel = pairs
            else:
                cylinder = pairs
            degree = Counter(v for e in pairs if e[0] // base != e[1] // base for v in e)
            assert all(degree[i] == quota for i in range(size))
    assert all((i, i + 1) in wheel for i in range(n - 1)) and (0, n - 1) in wheel
    _diameter(cylinder, nw)
    outer = Counter(v for e in edges if e[0] // nw != e[1] // nw for v in e)
    assert all(outer[i] == p.m for i in range(p.size))
    return _diameter(wheel, n), _diameter(cylinder, nw)


@pytest.mark.parametrize(
    "args,threshold",
    [
        ((4, 3), 1),
        ((6, 3), 2),
        ((10, 3), 3),
        ((4, 3, 2, 4), 1),
        ((6, 3, 2, 1), 2),
        ((8, 3, 3, 2), 2),  # Все 16 путей во внешние слои различны.
        ((16, 3, 2, 2), 3),  # Те же 16 путей, но два неизбежно возвращаются.
        ((4, 3, 3, 1), 3),
        ((4, 3, 2, 4, 2, 8), 1),
        ((4, 3, 3, 1, 2, 1), 3),
        ((4, 3, 3, 1, 2, 2), 2),
        ((4, 3, 5, 1, 2, 2), 3),  # Два перехода между цилиндрами дают возврат.
        ((4, 3, 2, 1, 3, 1), 3),
        ((6, 3, 2, 1, 2, 2), 2),
    ],
)
def test_threshold_and_all_copies(args, threshold):
    p = Spec(*args)
    if threshold > 1:
        assert decide(p, threshold - 1, monotonic() + 5)[:2] == ("UNSAT", None)
    status, edges, detail = decide(p, threshold, monotonic() + 5)
    assert status == "SAT", detail
    _check(p, edges, threshold)


def test_parent_can_have_larger_diameter_than_target():
    # У цилиндра из трёх K4 при L=1 диаметр три при любом паросочетании.
    # С двумя внешними соседями блок уже имеет диаметр два.
    p = Spec(4, 3, 3, 1, 2, 2)
    status, edges, detail = decide(p, 2, None)
    assert status == "SAT", detail
    assert _check(p, edges, 2) == (1, 3)
    # Аналогично, на десяти вершинах нет колеса степени три диаметра два.
    p = Spec(10, 3, 2, 10)
    status, edges, detail = decide(p, 2, None)
    assert status == "SAT", detail
    assert _check(p, edges, 2)[0] >= 3


@pytest.mark.parametrize(
    "p,chords,diameters",
    [
        (Spec(8, 3, 2, 8), [(0, 2), (1, 3), (4, 6), (5, 7)], (3, 2)),
        (Spec(6, 3, 2, 1, 2, 12), [(0, 3), (1, 4), (2, 5)], (2, 3)),
    ],
)
def test_nonoptimal_parent_is_permitted(p, chords, diameters):
    # Фиксируем заведомо неоптимальное колесо либо цилиндр на K3,3.
    # Верхний уровень полон между копиями, поэтому двух шагов хватает.
    with Solver(name="mc") as solver:
        model = free_sat._Model(solver, p, monotonic() + 5)
        for i, j in chords:
            solver.add_clause([model.adj[i][j]])
        edges = model.search(2)
    assert _check(p, edges, 2) == diameters
    better = Spec(p.n, p.k) if p.stage == 2 else Spec(p.n, p.k, p.w, p.l)
    assert decide(better, 2, None)[0] == "SAT"


def test_disconnected_cylinder_cannot_be_hidden_by_block():
    # В каждом цилиндре запрещаем все связи между первыми и последними
    # двумя слоями. Квоты по-прежнему выполнимы и весь блок имел бы D=2.
    p = Spec(4, 3, 4, 1, 2, 16)
    with Solver(name="mc") as solver:
        model = free_sat._Model(solver, p, monotonic() + 5)
        for i in range(8):
            for j in range(8, 16):
                solver.add_clause([-model.adj[i][j]])
        assert model.search(2) is None


def test_repeated_literals_and_pinned_paths():
    # По одному и тому же заданному графу сверяем вложенные радиусы
    # и обе стороны границы, включая радиус больше порядка графа.
    p = Spec(6, 3, 2, 1, 2, 1)
    edges = {
        (i, j)
        for i, j in combinations(range(p.size), 2)
        if (i // 6 == j // 6 and (j - i) % 2) or (i // 12 == j // 12 and j - i == 6) or j - i == 12
    }
    assert _diameter(edges, p.size) == 4
    for target in (2, 3, 4, 7):
        with Solver(name="mc") as solver:
            model = free_sat._Model(solver, p, monotonic() + 5)
            for i, j in edges:
                solver.add_clause([model.adj[i][j]])
            result = model.search(target)
        assert result == (sorted(edges) if target >= 4 else None)
    assert decide(p, 10**50, None)[0] == "SAT"


def test_limits_do_not_imply_unsat(monkeypatch):
    p = Spec(6, 3, 2, 1)
    assert decide(p, 1, monotonic() - 1)[:2] == ("UNKNOWN", None)
    monkeypatch.setattr(free_sat, "_MAX_LITERALS", 1)
    assert decide(p, 2, None)[:2] == ("UNKNOWN", None)


def test_interrupted_search(monkeypatch):
    monkeypatch.setattr(Solver, "solve_limited", lambda self, **kwargs: None)
    assert decide(Spec(4, 3), 1, monotonic() + 5)[:2] == ("UNKNOWN", None)


@pytest.mark.parametrize("target", [0, -1, 1.5, True])
def test_bad_target(target):
    with pytest.raises(ValueError):
        decide(Spec(4, 3), target, None)


def test_unlimited_interruption_is_not_unsat(monkeypatch):
    monkeypatch.setattr(Solver, "solve", lambda *_: None)
    assert decide(Spec(4, 3), 1, None)[:2] == ("UNKNOWN", None)


@pytest.mark.parametrize(
    "p",
    [
        Spec(14, 3, 2, 2),  # Внутри слоя доступно не более 12 вершин.
        Spec(24, 5, 2, 2),  # Два перехода всегда возвращают в исходный слой.
        Spec(16, 4, 3, 3),  # Неизбежны как минимум два возврата в среднем.
        Spec(4, 3, 2, 2, 4, 2),  # Каждой паре копий нужно ≥6 рёбер, доступно в сумме 16 у одной.
    ],
)
def test_infeasible_without_building_sat(p, monkeypatch):
    monkeypatch.setattr(free_sat, "Solver", lambda **kw: pytest.fail("Модель здесь не нужна"))
    assert decide(p, 2)[:2] == ("UNSAT", None)


@pytest.mark.parametrize(
    ("p", "target"),
    [
        (Spec(16, 4), 2),
        (Spec(12, 3, 2, 2), 2),  # Точная вместимость внутри каждой копии.
        (Spec(22, 3), 3),
    ],
)
def test_free_unsat_after_symmetry(p, target):
    assert decide(p, target, monotonic() + 10)[:2] == ("UNSAT", None)


@pytest.mark.parametrize(
    ("p", "target"),
    [
        (Spec(20, 3), 3),
        (Spec(9, 4, 2, 1), 2),  # Точная вместимость вне копии.
        (Spec(4, 3, 3, 2, 3, 3), 3),
        (Spec(4, 3, 2, 4, 3, 2), 2),  # Полный цилиндр.
    ],
)
def test_free_symmetry_order(p, target):
    status, edges, detail = decide(p, target, monotonic() + 10)
    assert status == "SAT", detail
    _check(p, edges, target)
    both = set(edges) | {(v, u) for u, v in edges}
    rows = [
        tuple((u, (u + d * j) % p.n) in both for j in range(2, p.n - 1))
        for u in range(p.n)
        for d in (1, -1)
    ]
    assert rows[0] == max(rows)
    for count, width in ((p.w, p.n), (p.c, p.n * p.w)):
        words = [
            tuple((0, offset + i) in both for i in range(width))
            for offset in range(width, width * count, width)
        ]
        assert words == sorted(words, reverse=True)


def test_every_small_wheel_orbit_has_a_representative():
    from engine.free_fallback import _graphs

    p = Spec(8, 3)
    with Solver(name="mc") as solver:
        model = free_sat._Model(solver, p, monotonic() + 5)
        model._symmetry()
        for edges in _graphs(p, None):
            images = [
                [model.adj[(i + s * u) % p.n][(i + s * v) % p.n] for u, v in edges]
                for i in range(p.n)
                for s in (1, -1)
            ]
            assert any(solver.solve(assumptions=row) for row in images)
