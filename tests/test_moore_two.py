"""Исключения Мура и явные старты для колёс диаметра два."""

import pytest

from engine import _native, rules, verify


def test_exceptions():
    for k in range(3, 65):
        for n in (k * k, k * k + 1):
            if (n * k) % 2:
                continue
            lb, cert = rules.bound(n, k)
            forbidden = n == k * k or k not in (3, 7, 57)
            assert lb == (3 if forbidden else 2)
            assert any(r["id"] == "moore_two" for r in cert) == forbidden
            assert rules.bound(n, k, disabled=("moore_two",))[0] == 2
    for args in [(8, 3, 2, 1), (10, 4, 5, 3), (13, 4, 2, 1)]:
        cert = rules.bound(*args)[1]
        assert any(r["id"] == "moore_two" for r in cert) == (args != (10, 4, 5, 3))


@pytest.mark.parametrize("n", range(5, 18))
def test_four_regular(n):
    expected = 1 if n == 5 else 2 if n <= 15 else 3
    r = _native.search(n, 4, 1, 0, (), (), 0, 0, 0, 42, b"", {"steps": 0})
    verify.check(n, 4, 1, 0, r["chords"], expected=expected)
    assert rules.bound(n, 4)[0] == expected


@pytest.mark.parametrize("k", range(4, 29))
def test_radix(k):
    a = (k // 2 + k % 2) // 2
    b = k // 2 - a
    end = (2 * a + 1) * (2 * b + 1 + k % 2)
    for n in sorted({k + 2, 2 * k + 1, 2 * k + 2, end - 2, end - 1, end}):
        if n * k % 2 or n > end:
            continue
        result = _native.search(n, k, 1, 0, (), (), 0, 0, 0, 42, b"", {"steps": 0})
        adj = verify.rebuild(n, k, 1, 0, result["chords"])
        assert all(
            set.union({v}, row, *(adj[x] for x in row)) == set(range(n)) for v, row in enumerate(adj)
        )
        assert result["steps"] == 0 and result["diameter"] == 2


def sweep():
    """Проверяет все порядки в гарантированной полосе, печатает число стартов с D>2."""
    size = missed = 0
    for k in range(4, 43):
        a = (k // 2 + k % 2) // 2
        b = k // 2 - a
        for n in range(k + 2, (2 * a + 1) * (2 * b + 1 + k % 2) + 1):
            if n * k % 2:
                continue
            r = _native.search(n, k, 1, 0, (), (), 0, 0, 0, 42, b"", {"steps": 0})
            size += 1
            missed += r["diameter"] != 2
    print(size, missed)


if __name__ == "__main__":
    sweep()
