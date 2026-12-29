"""Проверки запретов и границ применимости для свободных оснований."""

from itertools import product

import pytest

from engine.free_excess import exclusion
from engine.free_model import Spec


@pytest.mark.parametrize(
    "params",
    [
        (14, 13, 5, 3),  # Даже при полных колёсах не хватает повторных контактов.
        (13, 10, 7, 4),
        (12, 11, 5, 3),  # На трёх соседях невозможно паросочетание.
        (12, 11, 7, 4),  # Четырёхцикл и обязательный треугольник.
        (12, 7, 7, 4),  # При равенстве нужны K≥8.
        (4, 3, 3, 6, 5, 3),  # На верхнем уровне используются NW и K+L.
        (6, 5, 2, 6, 5, 3),
        (6, 3, 2, 2, 3, 2),  # Сумма степеней по модулю четыре.
        (7, 4, 2, 2, 3, 2),
        (8, 4, 2, 3, 3, 2),  # Подходящий остаток, но t=16/3.
        (8, 5, 2, 2, 3, 2),
        (16, 3, 2, 2, 2, 3),  # Дефект один.
    ],
)
def test_excess_excludes(params):
    assert exclusion(Spec(*params))


@pytest.mark.parametrize(
    "params",
    [
        (4, 3),
        (6, 5, 4, 2),  # Случай d=1, L=2 не исключён.
        (8, 3, 3, 2),
        (4, 3, 2, 1, 3, 2),
        (4, 3, 3, 1, 2, 2),
        (12, 11, 7, 4, 2, 84),  # Диаметр блока два при любом цилиндре.
        (6, 3, 2, 2, 3, 24),
    ],
)
def test_no_exclusion(params):
    assert exclusion(Spec(*params)) is None


def test_contact_inequality():
    # Независимая проверка знака и всех условий равенства, включая
    # отрицательные b при числе рёбер между двумя копиями больше N.
    for n, l in product(range(4, 17), range(2, 7)):
        if n <= l or n * (l - 2) >= 2 * l * l:
            continue
        for b in range(-n, n + 1):
            values = range(max(0, b), n + 1)
            for x, y in product(values, repeat=2):
                count = x * max(0, y - l) + y * max(0, x - l)
                diff = count - (l - 2) * (x + y - 2 * b) - 2 * l * (b - l)
                assert diff >= 0
                assert (diff == 0) == (x == y == b == l)
