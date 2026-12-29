"""Проверка цикла, всех степеней, одинаковых колёс и диаметра."""

import pytest

from engine.free_dense import edges
from engine.free_model import Spec
from engine.free_witness import check_graph


@pytest.mark.parametrize(
    "params",
    [
        (10, 3, 2, 3),
        (15, 4, 2, 3),
        (18, 5, 2, 3),
        (10, 3, 3, 5),
        (15, 4, 3, 6),
        (10, 4, 4, 5),
        (11, 4, 4, 5),
        (10, 3, 5, 9),
        (10, 3, 6, 8),
    ],
)
def test_dense(params):
    p = Spec(*params)
    graph = edges(p)
    assert graph == edges(p)
    assert check_graph(p, graph) == 2


def test_dense_scope():
    assert edges(Spec(10, 3)) is None
    assert edges(Spec(10, 3, 2, 3, 2, 1)) is None
    assert edges(Spec(10, 3, 3, 1)) is None
    assert edges(Spec(10, 5, 3, 3)) is None
    assert edges(Spec(64, 4, 2, 4)) is None
    assert edges(Spec(10**15, 4, 2, 3)) is None
    # Неудачное покрытие не доказывает минимальности выданного диаметра.
    assert check_graph(Spec(10, 3, 2, 2), edges(Spec(10, 3, 2, 2))) == 3


def test_native_dense_agrees():
    native = pytest.importorskip("engine._native")
    for n, k in ((8, 3), (10, 4), (13, 4), (18, 6), (19, 8), (63, 4)):
        for w in range(2, min(5, 128 // n) + 1):
            for l in range(w - 1, 3 * w):
                if n * w * l % 2:
                    continue
                p = Spec(n, k, w, l)
                graph = edges(p)
                expected = check_graph(p, graph) if graph else 0
                assert native.free_construction(n, k, w, l, 1, 0, 3) == expected


def test_native_dense_scope():
    native = pytest.importorskip("engine._native")
    for args in (
        (10, 3, 1, 0, 1, 0),
        (10, 3, 2, 3, 2, 1),
        (10, 3, 3, 1, 1, 0),
        (10, 5, 3, 3, 1, 0),
        (64, 4, 2, 4, 1, 0),
        (11, 3, 2, 4, 1, 0),
        (11, 4, 3, 3, 1, 0),
        (10, 3, 2, 11, 1, 0),
        (10, 3, 2, 3, 1, 2),
        (-1, 3, 2, 3, 1, 0),
        (0, 3, 2, 3, 1, 0),
        (10, 2**31 - 1, 2, 3, 1, 0),
    ):
        assert native.free_construction(*args, 3) == 0
