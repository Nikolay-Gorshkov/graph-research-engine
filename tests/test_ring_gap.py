"""Проверка оценок для хордальных колец и решёточных факторов."""

from math import gcd

import pytest

from research import chordal, ring_gap


def test_all_ordinary_rings():
    """Исходный алгоритм перебирает каждый допустимый шаг вплоть до N = 1000."""
    assert ring_gap.verify(1000) == (498, 177, 94)
    assert ring_gap.construct(36) == (6, 15)
    assert ring_gap.lower_bound(70) == 8
    assert ring_gap.construct(70) is None
    d, step = ring_gap.minimum(70)
    best, steps = chordal.minimum(70)
    assert d == best and step in steps


def test_constructions_without_enumeration(monkeypatch):
    """Проверяет обе границы и случай с большими целыми без выделения памяти под граф."""

    def forbidden(*args):
        raise AssertionError(args)

    monkeypatch.setattr(chordal, "minimum", forbidden)
    monkeypatch.setattr(ring_gap, "_search", forbidden)
    assert ring_gap.minimum(6) == (2, 3)
    assert ring_gap.minimum(12) == ring_gap.minimum(14) == (3, 5)
    assert ring_gap.minimum(20) == (4, 7)
    for r in (3, 7, 42, 10**32 + 1):
        m = 3 * r * (r + 1) + 1
        for n, d, step in (
            (6 * r * r - 4 * r, 2 * r, 6 * r - 1),
            (6 * r * r - 4 * r + 2, 2 * r, 6 * r - 1),
            (6 * r * r - 2 * r, 2 * r, 6 * r + 1),
            (2 * (m - r - 1), 2 * r + 1, 6 * r + 1),
            (2 * (m - r), 2 * r + 1, 6 * r + 1),
            (2 * (m - 1), 2 * r + 2, 6 * r + 3),
            (2 * m, 2 * r + 1, 6 * r + 3),
        ):
            assert ring_gap.minimum(n) == (d, step)
            assert ring_gap.lower_bound(n) == d
        fourth = 2 * (m - 2 * r + 1)
        d, step = ring_gap.minimum(fourth)
        assert ring_gap.diameter(fourth, step) == d == 2 * r + 1
        assert ring_gap.lower_bound(6 * r * r - 2 * r - 2) == 2 * r + 1
        if r >= 4:
            assert ring_gap.lower_bound(2 * (m - r - 2)) == 2 * r + 2
        assert ring_gap.lower_bound(2 * (m - r + 1)) == 2 * r + 2
        assert ring_gap.lower_bound(2 * (m + 1)) == 2 * r + 2


@pytest.mark.parametrize("n", [-4, 0, 4, 7, 37])
def test_bad_order(n):
    """Отклоняет параметры вне области определения."""
    for method in (ring_gap.lower_bound, ring_gap.construct, ring_gap.minimum):
        with pytest.raises(ValueError):
            method(n)


def test_lattice_covering():
    """Перебирает все подрешётки проверяемых индексов в нормальной форме Эрмита."""
    for r in range(2, 9):
        for e in (0, 1):
            tile = [
                (x, y) for x in range(-r, r - e + 1) for y in range(e - r, r + 1) if e - r <= y - x <= r
            ]
            size = 3 * r * r + (1 - e) * (3 * r + 1)
            assert len(tile) == size
            for index in range(size - r + 1, size + 1):
                covers = 0
                # Базис (a, 0), (b, d) даёт единственную нормальную форму каждого класса.
                for a in range(1, index + 1):
                    if index % a:
                        continue
                    d = index // a
                    for b in range(a):
                        residues = {((x - b * (y // d)) % a, y % d) for x, y in tile}
                        if len(residues) == index:
                            assert index == size
                            if e:
                                assert gcd(a, b, d) == r
                            covers += 1
                assert (covers > 0) == (index == size)


def test_fixed_chord_and_arbitrary_thresholds():
    """Проверяет и неоптимальные шаги прямым BFS, включая пороги выше минимума."""
    for n in range(6, 252, 2):
        pairs = {}
        for step in range(3, n // 2 + 1, 2):
            distance = max(chordal.distances(n, step, 0))
            assert ring_gap.diameter(n, step) == distance
            pairs[step] = distance
        best = min(pairs.values())
        for threshold in range(max(2, best - 1), best + 4):
            expected = {step for step, value in pairs.items() if value <= threshold}
            assert set(ring_gap._feasible(n // 2, threshold)) == expected


@pytest.mark.parametrize("step", [1, 2, 16, 19, -3])
def test_bad_chord(step):
    """Отражение шага должно выполняться до вызова diameter."""
    with pytest.raises(ValueError):
        ring_gap.diameter(36, step)


def test_large_orders_without_bitsets(monkeypatch):
    """Проверяет полный ответ на порядке за пределами опубликованной таблицы."""

    def forbidden(*args):
        raise AssertionError(args)

    monkeypatch.setattr(chordal, "minimum", forbidden)
    monkeypatch.setattr(chordal, "distances", forbidden)
    n = 10**9
    d, steps = ring_gap.all_minima(n)
    assert (d, steps) == (25865, [9709489, 235955925, 338130053])
    for step in steps:
        assert ring_gap.diameter(n, step) == d
    assert next(ring_gap._feasible(n // 2, d - 1), None) is None


def test_reject_modified_reference(tmp_path):
    """Проверяет отказ от сверки с неверным файлом публикации."""
    (tmp_path / "chord-opt-12-4000.csv").write_text("12,5,3\n")
    with pytest.raises(ValueError, match="Контрольная сумма"):
        ring_gap.check_reference(tmp_path)


def test_integer_bases_for_both_parities():
    """Проверяет удвоенное сравнение и особую ветвь p=2q прямым перебором."""
    from math import isqrt

    for m in range(3, 151):
        for d in range(2, 2 * isqrt(m) + 1):
            expected = set()
            for p in range(1, min(d, isqrt(4 * m // 3)) + 1):
                for q in range(p // 2 + 1):
                    for a in range(p):
                        b, rem = divmod(m + q * a, p)
                        if not rem and ring_gap._covers(d, p, q, a, b):
                            expected.add((p, q, a, b))
            assert set(ring_gap._bases(m, d)) == expected
            for basis in expected:
                actual = ring_gap._basis_diameter(*basis)
                assert actual <= d
                assert ring_gap._covers(actual, *basis)
                assert not ring_gap._covers(actual - 1, *basis)


def _eccentricity(adj):
    """Независимый обход при явном задании всех рёбер графа."""
    queue = [0]
    dist = [-1] * len(adj)
    dist[0] = 0
    for u in queue:
        assert len(adj[u]) == len(set(adj[u])) == 3
        for v in adj[u]:
            if dist[v] < 0:
                dist[v] = dist[u] + 1
                queue.append(v)
    assert len(queue) == len(adj)
    return max(dist)


def test_htg_grid_edges():
    """Строит HTG напрямую из вертикальных, плоских и замыкающих рёбер §2 Alspach."""
    for columns in range(1, 13):
        for rows in range(4, 42, 2):
            for jump in range(columns % 2, rows, 2):
                if columns == 1 and jump in (1, rows - 1):
                    continue
                adj = [[] for _ in range(columns * rows)]
                for i in range(columns):
                    for j in range(rows):
                        u = i * rows + j
                        v = i * rows + (j + 1) % rows
                        adj[u].append(v)
                        adj[v].append(u)
                        if (i + j) % 2:
                            other = (i + 1) * rows + j if i + 1 < columns else (j + jump) % rows
                            adj[u].append(other)
                            adj[other].append(u)
                assert ring_gap.htg_diameter(columns, rows, jump) == _eccentricity(adj)


def test_htg_families_and_counterexamples():
    """Известные серии и два граничных случая из arXiv:2007.05133v1, с. 15."""
    for m in (2, 3, 4, 5, 6, 7, 10**31, 10**32 + 3):
        assert ring_gap.htg_diameter(m, 6 * m, 3 * m) == 2 * m
        rhombic = 4 * m // 3 if m % 6 in (1, 4) else (4 * m + 2) // 3
        assert ring_gap.htg_diameter(m, 2 * m, m) == rhombic
    assert ring_gap.htg_diameter(2, 4, 0) == 3
    assert ring_gap.htg_diameter(1, 12, 3) == 4


def test_cyclic_haar_graphs():
    """Перебирает все тройки {0,s,t} по модулю m, включая несвязные примеры."""
    for m in range(3, 36):
        for s in range(1, m - 1):
            for t in range(s + 1, m):
                if gcd(m, s, t) > 1:
                    with pytest.raises(ValueError, match="несвязен"):
                        ring_gap.haar_diameter(m, (0, s, t))
                    continue
                adj = [[] for _ in range(2 * m)]
                for i in range(m):
                    for shift in (0, s, t):
                        j = m + (i + shift) % m
                        adj[i].append(j)
                        adj[j].append(i)
                d = _eccentricity(adj)
                assert ring_gap.haar_diameter(m, (0, s, t)) == d
                assert ring_gap.haar_diameter(m, (t + 1, 1, s + 1)) == d


def test_invalid_generalizations():
    """Проверяет исключение кратных рёбер и недопустимой чётности сдвига."""
    for params in ((0, 4, 0), (1, 2, 1), (2, 5, 0), (2, 6, 3), (1, 6, -1), (1, 6, 7)):
        with pytest.raises(ValueError):
            ring_gap.htg_diameter(*params)
    with pytest.raises(ValueError):
        ring_gap.haar_diameter(8, (0, 1, 8))


def test_cli(monkeypatch, capsys):
    """Различает заданный шаг и все оптимальные длины в интерфейсе командной строки."""
    monkeypatch.setattr("sys.argv", ["ring_gap.py", "36", "--all"])
    ring_gap.main()
    assert "D_CR=6  c=7,9,11,13,15" in capsys.readouterr().out
    monkeypatch.setattr("sys.argv", ["ring_gap.py", "36", "--step", "3"])
    ring_gap.main()
    assert "D=10" in capsys.readouterr().out
    for args in (["36", "--step", "2"], ["--all", "--verify", "12"]):
        monkeypatch.setattr("sys.argv", ["ring_gap.py", *args])
        with pytest.raises(SystemExit) as exc:
            ring_gap.main()
        assert exc.value.code == 2


def _follow_htg(columns, rows, jump, vertex, label):
    """Реализует одно ребро в координатах исходной сетки."""
    i, j = vertex
    direction = 1 if (i + j) % 2 else -1
    if label == "2":
        wrap, i = divmod(i + direction, columns)
        j += wrap * jump
    else:
        j += direction if label == "0" else -direction
    return i, j % rows


def test_htg_compressed_routes():
    """Проверяет все упорядоченные пары, независимо разворачивая маршрут на сетке."""
    for columns in range(1, 6):
        for rows in range(4, 12, 2):
            for jump in range(columns % 2, rows, 2):
                if columns == 1 and jump in (1, rows - 1):
                    continue
                params = columns, rows, jump
                largest = 0
                for source in map(lambda x: divmod(x, rows), range(columns * rows)):
                    dist = {source: 0}
                    queue = [source]
                    for current in queue:
                        for label in "012":
                            neighbor = _follow_htg(*params, current, label)
                            if neighbor not in dist:
                                dist[neighbor] = dist[current] + 1
                                queue.append(neighbor)
                    assert len(queue) == columns * rows
                    for target, expected in dist.items():
                        d, blocks = ring_gap.htg_route(*params, source, target)
                        assert d == expected == sum(len(word) * count for word, count in blocks)
                        assert len(blocks) <= 3
                        u = source
                        for word, count in blocks:
                            for label in word * count:
                                u = _follow_htg(*params, u, label)
                        assert u == target
                        largest = max(largest, d)
                assert largest == ring_gap.htg_diameter(*params)


def test_htg_huge_compressed_route():
    """Путь длины 10³⁰ не требует материализации ни графа, ни списка рёбер."""
    m = 10**30
    d, blocks = ring_gap.htg_route(m, 4, 0, (0, 0), (m // 2, 0))
    assert d == m
    assert len(blocks) <= 3
    assert sum(len(word) * count for word, count in blocks) == d
    with pytest.raises(ValueError):
        ring_gap.htg_route(2, 6, 0, (-1, 0), (0, 0))


def test_all_htg_and_haar_minima():
    """Сверяет все параметры и классы с прямым перебором на каждом порядке."""
    for size in range(6, 74, 2):
        m = size // 2
        tori = {}
        for columns in range(1, size // 4 + 1):
            rows, rem = divmod(size, columns)
            if rem or rows % 2:
                continue
            for jump in range(columns % 2, rows, 2):
                if columns == 1 and jump in (1, rows - 1):
                    continue
                params = columns, rows, jump
                tori[params] = ring_gap.htg_diameter(*params)
        best = min(tori.values())
        assert ring_gap.htg_minima(size) == (best, sorted(p for p, d in tori.items() if d == best))
        graphs = {}
        for s in range(1, m - 1):
            for t in range(s + 1, m):
                if gcd(s, t, m) == 1:
                    shifts = 0, s, t
                    graphs[shifts] = ring_gap.haar_diameter(m, shifts)
        best = min(graphs.values())
        d, reps = ring_gap.haar_minima(size)
        assert d == best
        found = set()
        for rep in reps:
            orbit = {
                tuple(sorted((u * (x - base)) % m for x in rep))
                for base in rep
                for u in range(1, m)
                if gcd(m, u) == 1
            }
            assert found.isdisjoint(orbit)
            found.update(orbit)
        assert found == {s for s, d in graphs.items() if d == best}


def test_optimal_wheel_matching():
    """Сверяет диаметр после перенумерации с исходным циклом и явными хордами."""
    for n in (*range(6, 302, 2), 900, 1890, 15840):
        for cyclic in (False, True):
            d, params, chords = ring_gap.optimal_wheel(n, cyclic=cyclic)
            expected = ring_gap.haar_minima(n) if cyclic else ring_gap.htg_minima(n)
            assert d == expected[0] == ring_gap.htg_diameter(*params)
            adj = [[(i - 1) % n, (i + 1) % n] for i in range(n)]
            for u, v in chords:
                adj[u].append(v)
                adj[v].append(u)
            assert _eccentricity(adj) == d
    assert ring_gap._cycle_order(3, 300, 113) is None
    with pytest.raises(AssertionError):
        ring_gap._matching(2, 4, 0, [0] * 8)


def test_separation_of_families():
    """Проверяет строгие различия между тремя оптимизационными задачами."""
    assert ring_gap.htg_minima(24) == (4, [(2, 12, 6)])
    assert ring_gap.haar_minima(24)[0] == 5
    assert ring_gap.haar_diameter(450, (0, -5, 33)) == ring_gap.haar_minima(900)[0] == 26
    assert ring_gap.minimum(900)[0] == 27
    assert ring_gap.htg_minima(15840)[0] == 105
    assert ring_gap.haar_minima(15840)[0] == 106
    assert ring_gap.minimum(15840)[0] == 107
