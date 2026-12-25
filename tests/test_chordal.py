"""Сравнение перебора хордальных колец с поиском в ширину из каждой вершины."""

import csv
from pathlib import Path

import pytest

from research.chordal import bounded_diameter, check_reference, comparison, distances, minimum


@pytest.mark.parametrize("n", range(6, 65, 2))
def test_all_chords(n):
    """Проверяет все пороги рядом с истинным диаметром и сохранение вариантов с равным минимумом.

    @param n Число вершин кольца.
    """
    diameters = {}
    for chord in range(3, n // 2 + 1, 2):
        d = max(max(distances(n, chord, i)) for i in range(n))
        diameters[chord] = d
        assert max(distances(n, n - chord, 0)) == d
        for upper in (0, d - 2, d - 1, d, d + 1):
            assert bounded_diameter(n, chord, upper) == min(d, upper + 1)

    best = min(diameters.values())
    assert minimum(n) == (best, [chord for chord, d in diameters.items() if d == best])
    r = best // 2
    assert n <= 2 * (1 + 3 * r * (r + 1))


@pytest.mark.parametrize("n", [0, 4, 7, 13])
def test_invalid_order(n):
    """Исключает размеры вне области параметров хордальных колец.

    @param n Недопустимое число вершин.
    """
    with pytest.raises(ValueError):
        minimum(n)


def test_cubic_series():
    """Сверяет вывод программы и проверяет размеры, при которых ограничение строго."""
    root = Path(__file__).resolve().parents[1] / "research"
    data = comparison(root / "inputs" / "atlas.csv")
    assert data == (root / "results" / "chordal.csv").read_text(encoding="utf-8")
    rows = list(csv.DictReader(data.splitlines()))
    assert [int(row["gap"]) for row in rows] == [0, 0] + [1] * 9
    assert rows[2]["N"] == "16" and rows[2]["steps"] == "5 7"


def test_incomplete_data(tmp_path):
    """Проверяет отказ при пропуске строки и при подмене внешней выгрузки.

    @param tmp_path Каталог, созданный pytest.
    """
    sample = tmp_path / "incomplete.csv"
    sample.write_text("kind,n,k,D\nP,12,3,3\n", encoding="utf-8")
    with pytest.raises(ValueError, match="11 задач"):
        comparison(sample)
    with pytest.raises(ValueError, match="chord-opt"):
        check_reference(sample)
