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
