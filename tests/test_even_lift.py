"""Независимая проверка P=Q=2 для чётного числа копий, L=W−1."""

from functools import reduce
from operator import or_

import pytest

from engine import even_lift


def _cases():
    # 8sW ≤ 4096. В первом перечне все нечётные простые степени W,
    # во втором W−1 — степень двойки. Шесть пар допускают оба описания.
    return sorted(
        {
            (n, w)
            for layers, shift in (((5, 7, 9, 11, 13, 17, 19), 0), ((5, 9, 17), 2))
            for w in layers
            for n in range(8 * (w - shift), 4096 // w + 1, 8 * (w - shift))
        }
    )


@pytest.mark.parametrize("n,w", _cases())
def test_even_lift(n, w):
    """Все 83 набора. Проверяем рёбра, два диаметра и уникальность пути к чужому слою."""
    k = (n - w + 1) // 2
    chords, links = even_lift.candidate(n, k, w)
    assert 2 * len(chords) == n * (k - 2)
    assert 2 * len(links) == n * w * (w - 1)
    assert k < n - 1 and k + w - 1 < n * w - 1

    # Строим основание из заданного цикла и возвращённых хорд, без таблиц поля.
    rows = [[(i - 1) % n, (i + 1) % n] for i in range(n)]
    for i, j in chords:
        assert 0 <= i < j < n and 1 < j - i < n - 1
        rows[i].append(j)
        rows[j].append(i)
    assert all(len(vs) == len(set(vs)) == k for vs in rows)
    local = [sum(1 << v for v in vs) for vs in rows]
    for i, vs in enumerate(rows):
        assert reduce(or_, map(local.__getitem__, vs), local[i]).bit_count() == n

    # В каждом чужом слое ровно один партнёр. Раскрываем пути с одним
    # или двумя переходами отдельно от внутрислойных шаров.
    mates = [[] for _ in range(n * w)]
    for u, v in links:
        assert 0 <= u // n < v // n < w
        mates[u].append(v)
        mates[v].append(u)
    for u, vs in enumerate(mates):
        assert len(vs) == w - 1
        assert {v // n for v in vs} == set(range(w)) - {u // n}
    outer = [sum(1 << v for v in vs) for vs in mates]
    for a in range(w):
        offset = a * n
        layer = outer[offset : offset + n]
        for x, vs in enumerate(rows):
            u = offset + x
            reached = reduce(or_, map(layer.__getitem__, vs), layer[x])
            for v in mates[u]:
                reached |= outer[v] | (local[v % n] << (v - v % n))
            # Два внешних шага в исходный слой дают только u.
            # В чужие слои направлено ровно (W−1)(1+2K+W−2) путей.
            # Полное покрытие в силу равенства означает отсутствие повторов.
            assert reached.bit_count() == (w - 1) * n + 1


@pytest.mark.parametrize("s", [3, 7, 15, 31, 63])
@pytest.mark.parametrize("t", [4, 8, 12, 16, 28, 48, 96])
def test_projective_majorities(s, t):
    """Блоки, дающие общего соседа по принципу Дирихле, в том числе за NW=4096."""
    a = even_lift._counts(s, t)
    h = t // 2
    for positive in (True, False):
        side = range(h, t) if positive else range(h)
        for i in range(t):
            counts = [a[i][j] if positive else s - (i == j) - a[i][j] for j in side]
            large = sum(2 * c > s for c in counts)
            if h == 2:
                assert large >= (2 if i in side else 1)
            elif positive:
                assert large >= h // 2 + 1
            else:
                assert large >= (h // 2 + 2 if i in side else h // 2 - 1)


@pytest.mark.parametrize(
    "n,k,w",
    [
        (0, -2, 5),
        (-40, -22, 5),
        (-24, -14, 5),
        (16, 6, 5),
        (24, 9, 5),
        (24, 11, 5),
        (40, 18, 3),
        (120, 53, 15),
        (104, 45, 15),
        (36, 16, 5),
        (16, 6, 4),
    ],
)
def test_outside(n, k, w):
    assert even_lift.candidate(n, k, w) is None


@pytest.mark.parametrize("n,w", [(24, 5), (56, 7), (56, 9), (72, 9)])
def test_extension(n, w):
    """Обе границы, неполное заполнение, переходы через половину и полный набор."""
    from engine.solver import construct

    base = (n - w + 1) // 2
    chords, links = even_lift.candidate(n, base, w)
    hi = n * (w - 1)
    for k in {base, n // 2 - 2}:
        for l in (w - 1, w, w + 1, 2 * w - 3, 2 * w - 2, hi // 2 + w, hi - 3, hi - 1, hi):
            h, e = even_lift.expanded(n, k, w, l)
            assert set(chords) <= set(h)
            assert set(links) <= set(e)
            assert len(h) == len(set(h)) == n * (k - 2) // 2
            assert len(e) == len(set(e)) == n * w * l // 2
            degrees = [2] * n
            external = [0] * (n * w)
            for x, y in h:
                assert 0 <= x < y < n and 1 < y - x < n - 1
                degrees[x] += 1
                degrees[y] += 1
            for x, y in e:
                assert 0 <= x // n < y // n < w
                external[x] += 1
                external[y] += 1
            assert set(degrees) == {k}
            assert set(external) == {l}
        for l in (w - 1, w, 2 * w - 3):
            result = construct(n, k, w, l)
            assert result["proved"] and result["diameter"] == 2


@pytest.mark.parametrize("s,w", [(7, 7), (9, 9), (7, 9), (15, 17)])
@pytest.mark.parametrize("t", [5, 7])
def test_odd_extension(s, w, t):
    from engine.solver import construct

    n = 2 * t * s
    k = (n - w + 1) // 2 + (s * t % 4 == 3)
    assert not even_lift.applies(n, k - 1, w, w)
    for l in (w - 1, w, 2 * w - 3):
        h, e = even_lift.expanded(n, k, w, l)
        assert len(h) == n * (k - 2) // 2
        assert len(e) == n * w * l // 2
        record = construct(n, k, w, l)
        assert record["proved"] and record["base_diameter"] == record["diameter"] == 2
