"""Проверка оценок для хордальных колец и решёточных факторов."""

from fractions import Fraction
from math import gcd

import pytest

from research import chordal, ring_gap


def test_all_ordinary_rings():
    """Исходный алгоритм перебирает каждый допустимый шаг вплоть до N = 1000."""
    assert ring_gap.verify(1000) == (498, 177, 106)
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
    for method in (ring_gap.lower_bound, ring_gap.htg_lower_bound, ring_gap.construct, ring_gap.minimum):
        with pytest.raises(ValueError):
            method(n)


def test_square_gap_bound_and_exact_family():
    """Проверяет добавку порядка N^(1/4) и формулу шага вне прежних полос."""
    for w in (*range(2, 75), 101, 10**50):
        for j in (w * w, w * w + 1, w * w + 2, 3 * w * w + 1):
            n = 2 * j * (3 * j + 2 * w)
            d = 2 * j + w
            assert ring_gap.htg_lower_bound(n) == d
            assert ring_gap._basis_diameter(2 * j, j, j, d) == d
            if w <= 101:
                assert list(ring_gap._bases(n // 2, d)) == [(2 * j, j, j, d)]
            assert len(ring_gap.htg_minima(n, up_to_isomorphism=True)[1]) == 1
            if gcd(j, w) == 1:
                diameter, step = ring_gap.construct(n)
                assert diameter == d == ring_gap.lower_bound(n) == ring_gap.diameter(n, step)
                assert ring_gap.all_minima(n) == (d, [step])
                assert ring_gap.haar_minima(n)[0] == d
            elif j == w * w:
                diameter, step = ring_gap.construct(n)
                assert diameter == d + 1 == ring_gap.lower_bound(n) == ring_gap.diameter(n, step)
                if w <= 101:
                    assert ring_gap.haar_minima(n)[0] == d + 1
    assert ring_gap.construct(628606432) == (20505, 6223219)
    assert ring_gap._strip_bound(628606432) == 20472
    assert ring_gap.htg_lower_bound(10**12) == 816684
    for m in range(3, 5001):
        bound = ring_gap.htg_lower_bound(2 * m)
        if bound > 2:
            assert next(ring_gap._bases(m, bound - 1), None) is None


def test_haar_bound_in_square_family():
    """Проверяет обе чётности, явный циклический фактор и оптимальные тройки."""
    for w in (2, 3, 5, 8, 10**80, 10**80 + 1):
        u = 1 + w % 2
        for j in (w * w, 2 * w * w, 2 * w * w + 1):
            m, d = j * (3 * j + 2 * w), 2 * j + w
            shifts = ring_gap._haar_shifts(m, 2 * j, j, j + 2 * u, d + u)
            best, triples = ring_gap.haar_minima(2 * m)
            assert ring_gap.htg_minima(2 * m)[0] == d <= best
            assert best <= ring_gap.haar_diameter(m, shifts) <= d + u
            assert triples and all(ring_gap.haar_diameter(m, s) == best for s in triples)


def test_two_extra_and_separation():
    """Проверяет все базисы ниже объявленных минимумов на умеренных примерах."""
    for w in range(5, 54, 4):
        j = 2 * w * w
        d = 2 * j + w
        n = 2 * j * (3 * j + 2 * w)
        shapes = list(ring_gap._bases(n // 2, d + 1))
        assert len(shapes) == 4 and all(gcd(*z) > 1 for z in shapes)
        assert ring_gap.htg_minima(n)[0] == d
        assert ring_gap.haar_minima(n)[0] == d + 2
        best, step = ring_gap.construct(n)
        assert best == d + 2 == ring_gap.lower_bound(n) == ring_gap.diameter(n, step)
    j, w = 125202, 342
    n = 2 * j * (3 * j + 2 * w)
    assert ring_gap.separation_certificate(4, j, w)
    assert ring_gap.htg_minima(n)[0] == 250746
    assert ring_gap.haar_minima(n)[0] == 250747
    assert ring_gap.minimum(n)[0] == 250751
    assert ring_gap.diameter(n, 14539093023) == 250751


def test_separation_generator_without_search(monkeypatch):
    """Крупные примеры проверяются целочисленной арифметикой без перебора решёток."""
    from math import isqrt

    def forbidden(*args):
        raise AssertionError(args)

    monkeypatch.setattr(ring_gap, "_bases", forbidden)
    for r in (1, 2, 3):
        j, w = ring_gap.separation_example(r)
        assert ring_gap.separation_certificate(r, j, w)
        assert not ring_gap.separation_certificate(r, j + 1, w)
        assert not ring_gap.separation_certificate(r, j, w + 2)
        assert ring_gap.htg_lower_bound(2 * j * (3 * j + 2 * w)) == 2 * j + w
        for x in range(1, 2 * r + 1):
            for v in range(2 * r - x + 1):
                z = x * (3 * x + 4 * w) + v * v
                assert isqrt(z) ** 2 < z
        for u in range(-r, r + 1):
            assert gcd(j, w + u) > 1
            assert gcd(j - 2 * u, w + 3 * u) > 1
    with pytest.raises(ValueError):
        ring_gap.separation_example(0)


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


def _eccentricity(adj, profile=None):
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
    if profile is not None:
        _check_profile(dist, profile)
    return max(dist)


def _htg_adjacency(columns, rows, jump):
    """Строит HTG напрямую из вертикальных, плоских и замыкающих рёбер §2 Alspach."""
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
    return adj


def test_htg_grid_edges():
    """Проверяет диаметр и слои прямым обходом решётки."""
    for columns in range(1, 13):
        for rows in range(4, 42, 2):
            for jump in range(columns % 2, rows, 2):
                if columns == 1 and jump in (1, rows - 1):
                    continue
                adj = _htg_adjacency(columns, rows, jump)
                profile = ring_gap.htg_profile(columns, rows, jump) if columns <= 7 and rows <= 24 else None
                assert ring_gap.htg_diameter(columns, rows, jump) == _eccentricity(adj, profile)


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
                profile = ring_gap.haar_profile(m, (0, s, t)) if m <= 18 else None
                d = _eccentricity(adj, profile)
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
        assert ring_gap.htg_lower_bound(size) <= best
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


def _check_profile(dist, profile):
    """Сверяет каждый слой, сумму и индекс Винера по независимому вектору расстояний."""
    assert profile.order == len(dist)
    assert profile.diameter == max(dist)
    assert profile.transmission() == sum(dist)
    assert profile.wiener() == len(dist) * sum(dist) // 2
    assert profile.mean_distance() == Fraction(sum(dist), len(dist) - 1)
    histogram = {}
    for radius, count, first, step in profile.distance_runs():
        for i in range(count):
            assert radius + 2 * i not in histogram
            histogram[radius + 2 * i] = first + i * step
    assert sorted(histogram) == list(range(max(dist) + 1))
    seen = 0
    for radius in range(-1, max(dist) + 3):
        layer = dist.count(radius)
        seen += layer
        assert histogram.get(radius, 0) == profile.sphere(radius) == layer
        assert profile.ball(radius) == seen


def test_ring_profiles_and_mean():
    """Проверяет также шаги с тем же диаметром и разным средним."""
    for n in range(6, 152, 2):
        pairs = {}
        for step in range(3, n // 2 + 1, 2):
            dist = chordal.distances(n, step, 0)
            _check_profile(dist, ring_gap.ring_profile(n, step))
            pairs[step] = max(dist), sum(dist)
        d, total = min(pairs.values())
        steps = [s for s, pair in pairs.items() if pair == (d, total)]
        assert ring_gap.minimum_with_mean(n) == (d, Fraction(total, n - 1), steps)
    assert ring_gap.minimum_with_mean(36) == (6, Fraction(118, 35), [7])


def test_huge_prism_and_piecewise_formula():
    """Призма C_n × K₂ имеет известный профиль, на длинных отрезках проверяем и внутренние точки."""
    for rows in (4, 10, 10**32, 2**1000):
        prism = ring_gap.htg_profile(2, rows, 0)
        assert prism.diameter == rows // 2 + 1
        assert prism.wiener() == rows * (rows * rows // 2 + rows)
        assert prism.sphere(rows // 2) == 3
        assert prism.sphere(rows // 2 + 1) == 1
    for profile in (
        prism,
        ring_gap.htg_profile(10**32, 10**40, 6732873510),
        ring_gap.haar_profile(10**44, (0, 3, 10**20)),
        ring_gap.ring_profile(10**50, 785641270231253),
    ):
        runs = profile.distance_runs()
        assert len(runs) <= 336
        size = 0
        for radius, count, first, step in runs:
            for i in (0, count // 3, count // 2, count - 1):
                assert first + i * step == profile.sphere(radius + 2 * i)
            size += first * count + step * count * (count - 1) // 2
        assert size == profile.order


def test_mean_cli(monkeypatch, capsys):
    """Проверяет точный вывод среднего расстояния дробью."""
    monkeypatch.setattr("sys.argv", ["ring_gap.py", "36", "--mean"])
    ring_gap.main()
    assert "D_CR=6  c=7  среднее=118/35" in capsys.readouterr().out


def test_zero_jump_transmission():
    """Независимая сумма по прямоугольнику смещений, включая пограничный случай A=B."""
    for a in (*range(1, 21), 10**80):
        for b in (*range(2, 21), 10**80):
            small = min(a, b)
            extra = 2 * (small**3 - small) // 3
            expected = 2 * a * b * (a + max(a, b)) + extra
            assert ring_gap.htg_profile(2 * a, 2 * b, 0).transmission() == expected
    assert ring_gap.htg_profile(6, 16, 0).wiener() == 26112
    assert ring_gap.htg_profile(8, 8, 0).wiener() == 9472


def test_polyhex_shift_and_open_range():
    """Строит рёбра в нумерации §2 Zhang, Xu, Yang без перехода к координатам HTG."""
    for p in range(2, 14):
        for q in range(1, 7):
            for t in range(p):
                if q == 1 and t in (0, p - 1):
                    with pytest.raises(ValueError):
                        ring_gap.polyhex_profile(p, q, t)
                    continue
                adj = [[] for _ in range(2 * p * q)]
                for j in range(q):
                    for i in range(2 * p):
                        u = j * 2 * p + i
                        v = j * 2 * p + (i + 1) % (2 * p)
                        adj[u].append(v)
                        adj[v].append(u)
                        if i % 2:
                            v = (j + 1) % q * 2 * p + (i + 1 + (2 * t if j == q - 1 else 0)) % (2 * p)
                            adj[u].append(v)
                            adj[v].append(u)
                _eccentricity(adj, ring_gap.polyhex_profile(p, q, t))
    for params in ((1, 2, 0), (3, 0, 0), (4, 2, 4), (5, 2, -1)):
        with pytest.raises(ValueError):
            ring_gap.polyhex_profile(*params)
    # Опубликованные режимы (таблицы I, II) и три ранее незаполненные ячейки таблицы II.
    for p, q, t, expected in (
        (9, 5, 2, 21105),
        (11, 6, 8, 62040),
        (12, 4, 9, 31584),
        (11, 4, 1, 21384),
        (12, 4, 4, 24384),
        (13, 5, 3, 52845),
    ):
        assert ring_gap.polyhex_profile(p, q, t).wiener() == expected


def test_htg_isomorphism_exceptions():
    """Проверяет, что одной эквивалентности решёток и одного профиля недостаточно."""
    key = ring_gap.htg_isomorphism_key
    for k in (2, 3, 4, 17, 10**40):
        assert key(k, 4, k) == key(k, 4, k + 2) == key(2, 2 * k, 2) == (1, 4 * k, 2 * k - 1)
    for n, representatives in ((8, 1), (16, 2), (18, 2), (24, 1), (36, 4), (200, 8)):
        d, params = ring_gap.htg_minima(n)
        keys = sorted({key(*t) for t in params})
        assert len(keys) == representatives
        assert ring_gap.htg_minima(n, up_to_isomorphism=True) == (d, keys)
    for n in (18, 36, 54):
        pappus_type = 3, n // 3, 3
        cyclic = 1, n, n // 3 - 1
        assert key(*pappus_type) != key(*cyclic)
        assert ring_gap.htg_profile(*pappus_type).wiener() == ring_gap.htg_profile(*cyclic).wiener()


def test_htg_isomorphism_independent():
    """Сравнивает все классы с прямой проверкой изоморфизма VF2++."""
    import networkx as nx

    for n in range(6, 32, 2):
        by_key = {}
        for columns in range(1, n // 4 + 1):
            rows, rem = divmod(n, columns)
            if rem or rows % 2:
                continue
            for jump in range(columns % 2, rows, 2):
                if columns == 1 and jump in (1, rows - 1):
                    continue
                params = columns, rows, jump
                adj = _htg_adjacency(*params)
                graph = nx.Graph({u: row for u, row in enumerate(adj)})
                key = ring_gap.htg_isomorphism_key(*params)
                if key in by_key:
                    assert nx.vf2pp_is_isomorphic(graph, by_key[key])
                else:
                    assert key == params
                    assert all(not nx.vf2pp_is_isomorphic(graph, g) for g in by_key.values())
                    by_key[key] = graph


def test_prescribed_even_gap(monkeypatch):
    """Проверяем составные P в том числе с 3|P и случай больших параметров."""

    def forbidden(*args):
        raise AssertionError("Явный сертификат не должен перебирать все базисы")

    monkeypatch.setattr(ring_gap, "_bases", forbidden)
    for r in (2, 4, 6, 8, 14, 20, 24, 26, 34, 44, 48, 80, 100):
        data = ring_gap.exact_separation(r, legacy=True)
        j, w, n = data["j"], data["w"], data["n"]
        assert n == 2 * j * (3 * j + 2 * w)
        assert ring_gap.separation_certificate(r, j, w)
        assert gcd(j, w + r + 1) == 1
        assert data["haar"] == data["htg"] + 1 == 2 * j + w + 1
        assert data["cr"] - data["haar"] == r
        assert ring_gap.diameter(n, data["step"]) == data["cr"]
        assert ring_gap.haar_diameter(n // 2, data["shifts"]) == data["haar"]
    for r in (0, -2, 1.5):
        with pytest.raises(ValueError):
            ring_gap.exact_separation(r)


def test_avoid_squares():
    # 4·1·3+3·1²+1² = 16. Нужна ветка выбора невычетов.
    assert not ring_gap._no_square(3, 3)
    w = ring_gap._avoid_squares(3, 3, 6, ring_gap._primes_after(16))
    assert w > 3 and w % 6 == 3 and ring_gap._no_square(3, w)


def test_prescribed_odd_gap():
    from math import isqrt

    for r in (1, 3, 5, 7, 9, 11, 15, 17, 21, 31):
        data = ring_gap.exact_separation(r, legacy=True)
        j, w, n = data["j"], data["w"], data["n"]
        z = w + r * r + r + 1
        assert isqrt(z) ** 2 == z
        assert gcd(2 * j - 1, 2 * isqrt(z) + 2 * r + 1) == 1
        assert data["cr"] - data["haar"] == r
        assert data["haar"] == 2 * j + w + 1
        assert ring_gap.separation_certificate(r, j, w)
        assert ring_gap.diameter(n, data["step"]) == data["cr"]


def test_full_search_from_order_alone(monkeypatch):
    """Поиск получает только N, без подсказки разрыва и построенного свидетеля."""
    for r in (1, 2, 3, 10, 31, 100):
        data = ring_gap.exact_separation(r)
        n = data["n"]
        d, steps = ring_gap.all_minima(n)
        assert d == data["cr"] and data["step"] in steps
        assert ring_gap.haar_minima(n)[0] == data["haar"] == d - r
        assert ring_gap.htg_minima(n)[0] == data["htg"]
        assert steps == sorted(set(steps))
        assert all(ring_gap.diameter(n, c) == d for c in steps)

    # При w=10^50 старый цикл пробовал порядка w абсцисс для полного ответа.
    calls = 0
    original = ring_gap._product_bases

    def counted(*args):
        nonlocal calls
        calls += 1
        yield from original(*args)

    monkeypatch.setattr(ring_gap, "_product_bases", counted)
    w = 10**50
    j = w * w
    n = 2 * j * (3 * j + 2 * w)
    d, steps = ring_gap.all_minima(n)
    assert 0 < calls <= 3
    assert d == 2 * j + w + 1 and len(steps) == 4
    assert all(ring_gap.diameter(n, c) == d for c in steps)


def test_complete_square_family_by_difference_of_squares():
    """Независимо перечисляет ν и знаки корня вместо перебора делителей δ."""
    from math import isqrt

    for j, w in ((125202, 342), (10**12, 10**6), (10**30 + 1, 10**10)):
        m = j * (3 * j + 2 * w)
        for r in range(1, 6):
            d = 2 * j + w + r
            expected = []
            for x in range(2 * r + 1):
                p = 2 * j - x
                k = 2 * r - x
                for nu in range(-k, k + 1, 2):
                    square = x * (3 * x + 4 * w) + nu * nu
                    root = isqrt(square)
                    if root * root != square:
                        continue
                    for v in {root, -root}:
                        delta, s = v + nu, v - nu
                        if not 0 <= delta <= p or (p - delta) % 2:
                            continue
                        q, a, b = (p - delta) // 2, (p + s) // 2, d - (k + nu) // 2
                        if 0 <= a < p and ring_gap._covers(d, p, q, a, b):
                            expected.append((p, q, a, b))
            assert sorted(ring_gap._bases(m, d)) == sorted(expected)


def test_speed_script_uses_pinned_revisions(monkeypatch):
    """Проверяет выбор ревизии без требования иметь историю Git в поставке тестов."""
    from research import check_ring_speed

    commands = []

    def show(args, cwd):
        commands.append(args)
        return b"from . import chordal"

    monkeypatch.setattr(check_ring_speed.subprocess, "check_output", show)
    assert check_ring_speed._reference().chordal is chordal
    assert check_ring_speed._reference("15a96db").chordal is chordal
    assert commands[0][-1].startswith("8830210")
    assert commands[1][-1].startswith("15a96db")
    with pytest.raises(KeyError):
        check_ring_speed._reference("HEAD")
    assert len(commands) == 2
