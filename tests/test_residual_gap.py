"""Сверка явных разрывов с полным поиском, которому известен только порядок."""

from math import isqrt

import pytest

from research import ring_gap


@pytest.mark.parametrize("uniform", (False, True))
def test_prescribed_from_order(uniform):
    for r in (*range(4, 71), 199, 338):
        data = ring_gap.exact_separation(r, uniform=uniform)
        n = data["n"]
        j, w, c = data["j"], data["w"], data["residual"]
        assert n == 2 * (j * (3 * j + 2 * w) + c)
        assert j >= w * w and c > 0
        if not uniform:
            assert data["center"] == int(r in (10, 58, 338))
        d, chords = ring_gap.all_minima(n)
        assert d == data["cr"] and data["step"] in chords
        assert ring_gap.haar_minima(n)[0] == data["haar"] == d - r
        assert ring_gap.htg_minima(n)[0] == data["htg"] == d - r
        assert chords == sorted(set(chords))


def test_large_gap_without_search(monkeypatch):
    def forbidden(*args):
        raise AssertionError("Явное решение не использует поиск по всем базисам")

    monkeypatch.setattr(ring_gap, "_bases", forbidden)
    for uniform in (False, True):
        data = ring_gap.exact_separation(10000, uniform=uniform)
        assert data["cr"] - data["haar"] == 10000
        assert data["n"].bit_length() < 200
    with pytest.raises(ValueError):
        ring_gap.exact_separation(5, legacy=True, uniform=True)


def test_possible_negative_period():
    for r in range(1, 11):
        for w in (3, 5, 11, 57, 12 * r**3 + 1):
            for c in (1, 7, 31, 250, r**4):
                values = (
                    3 * x * x + 4 * x * w + 4 * c + v * v
                    for x in range(-r, 2 * r + 1)
                    if x != 0
                    for v in range(2 * r - x + 1)
                )
                assert ring_gap._no_square(r, w, c) == all(y < 0 or isqrt(y) ** 2 != y for y in values)


def test_order_of_square_divisors():
    for p in (63, 64):
        for product in range(1, 240):
            upper = 30
            direct = [
                d
                for d in range(1, p + 1)
                if (d - p) % 2 == 0
                and product % d == 0
                and (product // d + d) % 2 == 0
                and product // d + d <= 2 * upper
            ]
            assert list(ring_gap._square_deltas(p, product, upper)) == direct
