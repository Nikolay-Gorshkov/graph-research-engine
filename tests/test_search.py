"""Независимые проверки графов, траекторий и контрольных точек C++."""

from collections import Counter, deque
from itertools import combinations, product
from math import gcd
from random import Random

import pytest

from engine import _native as native


def distances(n, edges):
    """Рассчитывает расстояния обычным обходом для проверки нативного ядра.

    @param n Число вершин в колесе.
    @param edges Неориентированные рёбра в нумерации с нуля.
    """
    adj = [set() for _ in range(n)]
    for x, y in edges:
        assert 0 <= x < n and 0 <= y < n and x != y and y not in adj[x]
        adj[x].add(y)
        adj[y].add(x)
    for start in range(n):
        d = [-1] * n
        d[start] = 0
        queue = deque([start])
        while queue:
            u = queue.popleft()
            for v in adj[u]:
                if d[v] < 0:
                    d[v] = d[u] + 1
                    queue.append(v)
        yield d


def diameter(n, edges):
    """Возвращает эталонный диаметр по списку рёбер.

    @param n Число вершин в колесе.
    @param edges Неориентированные рёбра в нумерации с нуля.
    """
    d = list(distances(n, edges))
    return -1 if any(-1 in row for row in d) else max(map(max, d))


def all_edges(n, w, chords, external):
    """Разворачивает локальные хорды и внешние связи в полный список рёбер.

    @param n Число вершин в колесе.
    @param w Число одинаковых слоёв.
    @param chords Хорды одной копии колеса.
    @param external Межслойные рёбра в сквозной нумерации.
    """
    wheel = [(i, (i + 1) % n) for i in range(n)] + list(chords)
    return [(u + n * a, v + n * a) for a in range(w) for u, v in wheel] + list(external)


def verify(args, result):
    """Сверяет степени и метрики результата независимым способом.

    @param args Аргументы вызова.
    @param result Результат нативного поиска.
    """
    n, k, w, l = args
    f1, f2 = result["chords"], result["external"]
    assert f1 == sorted(f1) and f2 == sorted(f2)
    assert all(0 <= u < v < n and 1 < v - u < n - 1 for u, v in f1)
    assert all(0 <= u < v < n * w and u // n != v // n for u, v in f2)
    assert Counter(i for e in f1 for i in e) == Counter({i: k - 2 for i in range(n)})
    assert Counter(i for e in f2 for i in e) == Counter({i: l for i in range(n * w)})
    edges = all_edges(n, w, f1, f2)
    d = list(distances(n * w, edges))
    assert min(map(min, d)) == 0
    assert max(map(max, d)) == result["diameter"]
    t = result["stats"]["threshold"]
    assert sum(v > t for row in d for v in row) // 2 == result["stats"]["best_q"]


def search(args, *, steps=0, chords=(), external=(), cap=0, target=0, seed=3, state=b"", **opts):
    """Запускает нативный поиск с заданным бюджетом и начальным состоянием.

    @param args Аргументы вызова.
    @param steps Бюджет шагов улучшения.
    @param chords Хорды одной копии колеса.
    @param external Межслойные рёбра в сквозной нумерации.
    @param cap Верхнее ограничение на диаметр основания.
    @param target Проверяемый порог диаметра.
    @param seed Начальное состояние генератора случайных чисел.
    @param state Контрольная точка поиска.
    @param opts Дополнительные параметры нативного поиска.
    """
    return native.search(*args, chords, external, cap, target, 0, seed, state, dict(steps=steps, **opts))


def test_all_simple_graphs_up_to_five_and_word_boundaries():
    """Сверяет малые графы и случаи на границах машинного слова."""

    def compare(n, edges):
        """Сопоставляет нативные расстояния с эталонными."""
        expected = diameter(n, edges)
        for method in ("bfs", "bit", "auto"):
            assert native.diameter(n, edges, method) == expected
        for t in range(-1, 7):
            assert native.within(n, edges, t) == (0 <= expected <= t)

    for n in range(1, 6):
        pairs = list(combinations(range(n), 2))
        for mask in range(1 << len(pairs)):
            compare(n, [e for i, e in enumerate(pairs) if mask & (1 << i)])
    rng = Random(73)
    for n in (63, 64, 65, 127, 128, 129):
        compare(n, [(i, i + 1) for i in range(n - 1)])
        for p in (0.01, 0.07, 0.24):
            compare(n, [(u, v) for u, v in combinations(range(n), 2) if rng.random() < p])


@pytest.mark.parametrize("start", ("auto", "cyclic", "random", "permutation", "affine"))
def test_starts(start):
    """Проверяет построение допустимого начального графа.

    @param start Способ выбора начальной конфигурации.
    """
    for n, k in ((4, 3), (5, 4), (6, 3), (7, 4), (8, 5), (10, 4)):
        h = search((n, k, 1, 0), start=start)
        verify((n, k, 1, 0), h)
        for w in range(2, 6):
            maximum = n * (w - 1)
            for l in {1, 2, 3, 4, 5, maximum - 1, maximum}:
                if l > maximum or n * w * l % 2:
                    continue
                args = n, k, w, l
                r = search(args, chords=h["chords"], start=start)
                assert r["chords"] == h["chords"]
                verify(args, r)


@pytest.mark.parametrize("k", (8, 9, 10, 11, 12, 16))
def test_two_rows(k):
    """Проверяет конструкцию с двумя рядами вершин.

    @param k Степень вершины внутри колеса.
    """
    n = 4 * k + 6
    args = (n, k, 1, 0)
    h = search(args, start="two_rows")
    verify(args, h)
    assert h["diameter"] == 2
    for l in range(2, 5):
        args = n, k, 3, l
        r = search(args, chords=h["chords"])
        verify(args, r)
        assert r["diameter"] == 3


@pytest.mark.parametrize("method", ("anneal", "local", "tabu", "random"))
@pytest.mark.parametrize(
    "args,cap",
    [
        ((16, 5, 1, 0), 0),
        ((9, 4, 2, 2), 0),
        ((9, 4, 2, 2), 2),
        ((8, 3, 4, 1), 2),
        ((15, 4, 5, 2), 3),
    ],
)
def test_resume_and_incremental_match_full_recalculation(args, cap, method):
    """Сравнивает продолженный и пошаговый расчёт с полным пересчётом.

    @param args Аргументы вызова.
    @param cap Верхнее ограничение на диаметр основания.
    @param method Метод получения результата.
    """
    options = dict(cap=cap, joint=bool(cap), method=method, restart=19)
    continuous = search(args, steps=283, incremental=True, **options)
    full = search(args, steps=283, incremental=False, **options)
    first = search(args, steps=103, **options)
    last = search(args, steps=180, state=first["state"], seed=939, **options)
    assert continuous["state"] == full["state"] == last["state"]
    assert first["steps"] + last["steps"] == continuous["steps"] == 283
    assert first["accepted"] + last["accepted"] == continuous["accepted"]
    for key in ("chords", "external", "diameter"):
        assert continuous[key] == full[key] == last[key]
    assert continuous["stats"]["restarts"] > 0
    assert continuous["stats"]["q"] == full["stats"]["q"]
    verify(args, continuous)
    if cap:
        n = args[0]
        assert diameter(n, all_edges(n, 1, continuous["chords"], [])) <= cap


def test_incremental_after_each_step_and_rollback():
    """Проверяет метрики после каждого шага и его отмены."""
    args = (9, 4, 2, 2)
    state = b""
    moves = 0
    for _ in range(80):
        a = search(args, steps=1, joint=True, cap=2, state=state, incremental=True)
        b = search(args, steps=1, joint=True, cap=2, state=state, incremental=False)
        assert a["state"] == b["state"]
        assert a["stats"]["q"] == b["stats"]["q"]
        moves += a["stats"]["incremental"]
        state = a["state"]
    assert moves > 0


def test_chapter_example_and_fixed_parent():
    """Проверяет сохранение выбранного основания при локальном поиске."""
    chords = [(0, 2), (1, 4), (3, 5)]
    args = (6, 3, 2, 1)
    r = search(args, chords=chords, steps=2000, target=2)
    verify(args, r)
    assert r["diameter"] == 2
    assert r["chords"] == chords
    second = search(args, chords=chords, steps=50, target=2, state=r["state"])
    assert second["steps"] == 0 and second["state"] == r["state"]
    with pytest.raises(ValueError):
        search(args, chords=[(0, 3), (1, 4), (2, 5)], state=r["state"])


def test_affine_against_enumeration():
    """Сопоставляет аффинную конструкцию с прямым перебором."""
    for n, k in ((5, 4), (6, 3), (7, 4), (8, 3), (9, 4)):
        h = search((n, k, 1, 0), start="cyclic")["chords"]
        for target, l in product((1, 2, 3, 4), range(1, n + 1)):

            def valid(a, s):
                """Проверяет допустимость параметров аффинного соединения."""
                e = [(x, n + (a * x + d) % n) for x in range(n) for d in (0, *s)]
                return diameter(2 * n, all_edges(n, 2, h, e)) <= target

            expected = any(
                valid(a, s) for a in range(1, n) if gcd(n, a) == 1 for s in combinations(range(1, n), l - 1)
            )
            answer = native.affine(n, h, l, target, 100000)
            assert bool(answer) == expected
            if answer:
                assert len(answer) == n * l
                assert diameter(2 * n, all_edges(n, 2, h, answer)) <= target
        assert not native.affine(n, h, 1, 3, 0)


def test_affine_regression():
    """Воспроизводит контрольные примеры аффинного соединения."""
    h = search((25, 4, 1, 0))
    assert h["diameter"] == 3
    for l in (1, 3, 6, 25):
        t = 3 if l < 6 else 2
        e = native.affine(25, h["chords"], l, t, 1200000)
        assert len(e) == 25 * l
        assert diameter(50, all_edges(25, 2, h["chords"], e)) == t


def test_invalid_and_disconnected():
    """Сверяет реакцию на недопустимые и несвязные графы."""
    for e in ([(0, 1), (1, 0)], [(-1, 3)], [(0, 0)], [(1, 7)]):
        with pytest.raises(ValueError):
            native.diameter(4, e)
    for args in ((5, 3, 1, 0), (6, 7, 1, 0), (5, 4, 3, 1), (8, 3, 2, 9), (8, 3, 1, 1)):
        with pytest.raises(ValueError):
            search(args)
    with pytest.raises(ValueError):
        search((6, 3, 1, 0), chords=[(0, 3), (0, 2), (1, 4)])
    with pytest.raises(ValueError):
        search((4, 3, 4, 1), external=[(i, i + 4) for i in (*range(4), *range(8, 12))])
    with pytest.raises(ValueError):
        search((8, 3, 2, 1), joint=True, cap=1)
    with pytest.raises(ValueError):
        native.affine(6, [(0, 2), (1, 4), (3, 5)], 1, 2, 100)
    args = (8, 3, 1, 0)
    state = search(args, steps=8)["state"]
    for damaged in (state[:4], state[:-1], state[:-1] + bytes([state[-1] ^ 1])):
        with pytest.raises(ValueError):
            search(args, state=damaged)
    with pytest.raises(ValueError):
        search((10, 3, 1, 0), state=state)
    with pytest.raises(ValueError):
        search(args, state=state, method="tabu")
