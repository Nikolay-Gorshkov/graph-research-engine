"""Контрольные коды GRE1 и индексация неявных каталогов."""

import random
from itertools import permutations

import pytest

from engine import _native
from engine import codec as c


@pytest.mark.parametrize("n", range(4, 17))
def test_virtual_catalog(n):
    """Проверяет взаимную обратимость номера класса и его представителя.

    @param n Число вершин в колесе.
    """
    rng = random.Random(n)
    m = c.implicit_count(n)
    if n <= 8:
        labels = set()
        for p in permutations(range(n)):
            e = [(i, n + j) for i, j in enumerate(p)]
            code = c.implicit_rank(n, e)
            assert c.implicit_at(n, code) == tuple(_native.canon(n, 2, e))
            labels.add(code)
        assert labels == set(range(m))
    else:
        for index in [0, m - 1, m // 2] + [rng.randrange(m) for _ in range(100)]:
            e = c.implicit_at(n, index)
            assert c.implicit_rank(n, e) == index
            assert tuple(_native.canon(n, 2, e)) == e
    if n == 16:
        assert m == 10461418047368
    with pytest.raises(IndexError):
        c.implicit_at(n, m)


def test_codec_random():
    """Сверяет упаковку и декодирование случайных множеств рёбер."""
    rng = random.Random(451837)
    for _ in range(250):
        n = rng.randrange(4, 100) * 2
        k = rng.randrange(3, n)
        w = rng.randrange(1, 5)
        l = rng.randrange(1, min(n * (w - 1), 40) + 1) if w > 1 else 0
        data = _native.search(n, k, w, l, [], [], 0, 0, 0, rng.randrange(2**64))
        for copies, links, edges in [(1, 0, data["chords"]), (w, l, data["external"])][: 2 if w > 1 else 1]:
            buf = c.pack(n, k, copies, links, edges)
            assert c.unpack(n, k, copies, links, buf) == c.pairs(edges)
            assert c.pack(n, k, copies, links, list(reversed(edges))) == buf


def test_admissible_bijection():
    """Проверяет взаимную однозначность индексов и допустимых пар."""
    for n in range(4, 22):
        for w in range(1, 5):
            allowed = [
                (a, b)
                for a in range(n * w)
                for b in range(a + 1, n * w)
                if (w == 1 and 1 < b - a < n - 1) or a // n != b // n
            ]
            assert list(c.indices(n, w, allowed)) == list(range(len(allowed)))
            assert list(c.from_indices(n, w, range(len(allowed)))) == allowed


def test_corrupt():
    """Проверяет отказ при нарушении формата GRE1."""
    with pytest.raises(ValueError):
        c.pack(4, 3, 1, 0, [(0, 2), (2, 0)])
    with pytest.raises(ValueError):
        c.pack(4, 3, 1, 0, [(0, 2), (2, 3)])
    with pytest.raises(ValueError):
        c.implicit_rank(4, [(0, 4), (1, 4), (2, 5), (3, 7)])
    with pytest.raises(ValueError):
        c.unpack(4, 3, 1, 0, b"X")


@pytest.mark.parametrize(
    "n,w,l,code,key",
    [
        (4, 1, 0, 128, "4aa39b5675e07980a14d146d7d087ba2"),
        (44, 3, 4, 1, "c673fe869206fe376548eb1457d51b19"),
        (6, 1, 0, 2, "7833e2e6540f89795fbbca11a2ba995f"),
        (16, 3, 12, 3, "831a9131f247af6c8156cee1a2021622"),
        (4, 2, 1, 4, "4338de16ae64cf3dddbe09fa0a1a4f90"),
        (8, 1, 0, 5, "ea7affa4dbfa6155f52f5a853019d723"),
        (4, 2, 2, 6, "65f5eaf253d6dc1f1ab024a640808e97"),
        (4, 2, 3, 132, "84e8d69f078c092778695a1db81d3c22"),
    ],
)
def test_gre1_normal_order(n, w, l, code, key):
    """Сравнивает двоичные коды и ключи с контрольными записями GRE1.

    @param n Число вершин в колесе.
    @param w Число одинаковых слоёв.
    @param l Внешняя степень вершины в цилиндре.
    @param code Ожидаемое представление в GRE1.
    @param key Ключ записи.
    """
    if w == 1:
        edges = [(v, v + n // 2) for v in range(n // 2)]
    else:
        edges = [
            (n * i + v, n * j + (v + shift) % n)
            for i in range(w)
            for j in range(i + 1, w)
            for v in range(n)
            for shift in range(l // (w - 1))
        ]
    reverse = [(b, a) for a, b in reversed(edges)]
    wire = c.pack(n, 3, w, l, reverse, compress=False)
    assert wire[2] == code and c.fingerprint(n, 3, w, l, reverse).hex() == key
    assert wire == c.pack(n, 3, w, l, edges, compress=False)
    assert c.unpack(n, 3, w, l, wire) == tuple(sorted(edges))
    with pytest.raises(ValueError, match="Повтор"):
        c.pack(n, 3, w, l, edges[:-1] + [edges[0][::-1]])
