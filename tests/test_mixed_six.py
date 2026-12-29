"""Контроль таблиц на границе W=6, m=10."""

from itertools import product

from research.check_mixed_six import TRANSPOSE, TYPES, _local, _profiles, _triple, check


def test_types_and_symmetries():
    assert set(TYPES) == {(a, b, 2 - b, 2 - a) for a, b in product(range(3), repeat=2)}
    for i, (a, b, c, d) in enumerate(TYPES):
        assert TYPES[TRANSPOSE[i]] == (a, c, b, d)
    for a, b, c in product(range(9), repeat=3):
        result = _triple(a, b, c)
        assert result == _triple(TRANSPOSE[a], c, b)
        assert result == _triple(b, a, TRANSPOSE[c])


def test_local_filter_is_only_necessary():
    # Без ограничения на общий вектор цветов локальный фильтр допускает
    # полностью смешанную таблицу. У вершины C(10,5) возможных профилей.
    table = tuple(tuple(8 if i != j else -1 for j in range(6)) for i in range(6))
    assert len(list(_profiles(table, 0))) == 252
    assert _local(table)


def test_exhaustion():
    assert check() == (4053, 50, 0)
