"""Проверки трёх плотных слоёв на всём малом диапазоне и на границах блоков."""

from itertools import combinations

import pytest

from engine import _native, codec, three_dense, verify


def _check(n, k):
    """Проверяет результат в его окончательной нумерации, без генератора шагов."""
    h, e = three_dense.candidate(n, k)
    adj = verify.rebuild(n, k, 1, 0, h)
    assert _native.diameter(n, codec.ring(n) + h, "bfs") == (1 if k == n - 1 else 2)
    assert _native.diameter(3 * n, codec.all_edges(n, 3, h, e), "bfs") == 2

    perm = {i: j - n for i, j in e if i < n <= j < 2 * n}
    assert sorted(perm.values()) == list(range(n))
    assert all(perm[perm[i]] == i for i in perm)
    assert sum(perm[i] == i for i in perm) == n % 2
    assert len(e) == 3 * n
    assert set(e) == {(a * n + i, b * n + perm[i]) for a, b in combinations(range(3), 2) for i in perm}
    for i, j in combinations(range(n), 2):
        if j != perm[i]:
            assert j in adj[i] or perm[j] in adj[perm[i]]


@pytest.mark.parametrize("n", range(4, 41))
def test_dense_orders(n):
    for k in range(2, n + 1):
        if k < 3 or k >= n or n * k % 2 or 2 * k < n:
            assert three_dense.candidate(n, k) is None
        else:
            _check(n, k)


@pytest.mark.parametrize("n,k", [(128, 64), (130, 65), (131, 66), (255, 128), (255, 252), (256, 128)])
def test_dense_blocks(n, k):
    _check(n, k)


def test_same_numbering_is_not_enough():
    """Треугольники по одинаковым номерам вместо инволюции могут увеличить диаметр."""
    n = 8
    h, e = three_dense.candidate(n, 4)
    identity = [(n * a + i, n * b + i) for a, b in combinations(range(3), 2) for i in range(n)]
    assert verify.check(n, 4, 3, 2, h, e)["diameter"] == 2
    assert verify.check(n, 4, 3, 2, h, identity)["diameter"] == 3


if __name__ == "__main__":
    # Полный диапазон до 256, вне быстрого набора pytest.
    count = 0
    for n in range(4, 257):
        for k in range(max(3, (n + 1) // 2), n):
            if n * k % 2:
                continue
            h, e = three_dense.candidate(n, k)
            assert 2 * len(h) == n * (k - 2), (n, k)
            assert _native.diameter(3 * n, codec.all_edges(n, 3, h, e)) == 2, (n, k)
            count += 1
    print("Проверено диаметров", count)
