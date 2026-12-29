"""Независимая сверка запретов для нечётных W при N=2K+W−1."""

from itertools import product
from math import isqrt

from engine import tight_layers


def _direct(n, k, w):
    """Перебирает α, проверяя целочисленность β без факторизации и теста решётки."""
    if n > k * k + 1 or (k, n) == (3, 10):
        return True
    degree = w - 2
    options = {}
    for d in range(1, 2 * k, 2):
        e2 = d**2 + 4 * (w - 1)
        e = isqrt(e2)
        if e * e == e2:
            options[d] = [a for a in range(1 - n, n) if (a * d * w) % e == 0]
    if not options:
        return True
    last = max(options, key=lambda d: len(options[d]))
    values = set(options.pop(last))
    for coefficients in product(*options.values()):
        alpha = dict(zip(options, coefficients, strict=True))
        a, rem = divmod(degree - sum(a * d for d, a in alpha.items()), last)
        if rem or a not in values:
            continue
        alpha[last] = a
        if sum(abs(a) * d**2 for d, a in alpha.items()) > degree * (n - degree):
            continue
        non_bipartite = 1 - alpha.get(degree, 0)
        if not 0 <= non_bipartite <= n // (degree + 1):
            continue
        if not non_bipartite and n < 4 * degree and n % 4 == 0:
            continue
        moment = sum(a * d**3 for d, a in alpha.items())
        h, rest_h = divmod((2 * k + 1) ** 3 + moment - n * (12 * k + 1), 48)
        b, rest_b = divmod(degree**3 - moment, 6)
        if (
            not rest_h
            and not rest_b
            and 0 <= 6 * h <= n * k * (k - 1)
            and 0 <= 6 * b <= n * degree * (degree - 1)
        ):
            return False
    return True


def test_all_odd_parameters():
    count = 0
    for w in range(5, 65, 2):
        for k in range(3, 4096 // w):
            n = 2 * k + w - 1
            if n * w > 4096:
                break
            assert tight_layers.impossible(n, k, w) == _direct(n, k, w), (n, k, w)
            count += 1
    assert count == 2259


def test_all_construction_parameters():
    """Включает все допустимые простые степени в пределах NW ≤ 4096."""
    count = 0
    for w in (5, 7, 9, 11, 13, 17, 19, 23, 25, 27, 29, 31, 37, 41, 43):
        for n in range(2 * w, 4096 // w + 1, 2 * w):
            if n % 8 == 2 and (w, n) != (5, 10):
                assert not tight_layers.impossible(n, (n - w + 1) // 2, w)
                count += 1
    assert count == 52


def test_mixed_moments():
    for n, k, w in [(20, 5, 11), (24, 7, 11), (44, 17, 11), (24, 6, 13)]:
        assert tight_layers.impossible(n, k, w)
