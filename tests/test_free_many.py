"""Проверки упаковки дополнения и диаметров без готовых ответов из таблиц."""

from collections import Counter

from engine.free_many import _missing, diameter, edges
from engine.free_model import Spec
from engine.free_witness import check_graph


def test_disjoint_shift():
    for n in range(4, 54):
        for h in range(n // 2):
            if n * h % 2:
                continue
            shift, pairs = _missing(n, h)
            undirected = {tuple(sorted(e)) for e in pairs}
            assert len(undirected) == len(pairs)
            assert all(x < y for x, y in undirected)
            degrees = Counter(x for e in pairs for x in e)
            assert all(degrees[x] == h for x in range(n))
            for x, y in pairs:
                image = tuple(sorted(((x + shift) % n, (y + shift) % n)))
                assert image not in undirected


def test_many_diameter():
    # Нечётные размеры, половина нечётного числа паросочетаний,
    # разные сдвиги в слоях, предельная квота и полное дополнение.
    for n, k, w, l in (
        (4, 3, 5, 9),
        (5, 4, 4, 9),
        (6, 3, 2, 4),
        (6, 4, 2, 3),
        (6, 3, 3, 9),
        (7, 4, 3, 8),
        (8, 4, 3, 9),
        (9, 6, 2, 5),
        (10, 5, 3, 13),
        (10, 6, 2, 5),
        (14, 7, 3, 17),
        (4, 3, 2, 4),
    ):
        for c in (3, 4, 5):
            full = n * w * (c - 1)
            for m in (c - 1, c, full - 1, full):
                if n * w * c * m % 2:
                    continue
                p = Spec(n, k, w, l, c, m)
                witness = edges(p)
                assert witness is not None
                assert diameter(p) == check_graph(p, witness) == (1 if p.degree == p.size - 1 else 2)


def test_number_does_not_build_a_witness(monkeypatch):
    def forbidden(*args):
        raise AssertionError("Числовая оценка не требует построения графа")

    monkeypatch.setattr("engine.free_many._missing", forbidden)
    monkeypatch.setattr("engine.free_many.edges", forbidden)
    assert diameter(Spec(10, 6, 2, 5, 3, 3)) == 2
    assert diameter(Spec(8, 7, 3, 16, 5, 96)) == 1
    assert diameter(Spec(6, 3, 2, 3, 3, 2)) is None


def test_outside_construction():
    assert edges(Spec(8, 4)) is None
    assert edges(Spec(8, 4, 2, 4, 2, 1)) is None
    assert edges(Spec(8, 4, 2, 4, 3, 1)) is None
    assert edges(Spec(8, 3, 2, 4, 3, 2)) is None
    assert edges(Spec(6, 3, 2, 3, 3, 2)) is None
