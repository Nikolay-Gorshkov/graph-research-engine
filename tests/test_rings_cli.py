"""Доступ к решёточным алгоритмам без записи в базу GRE."""

import json
import sys

import pytest

from engine import __main__, verify


def _run(monkeypatch, capsys, tmp_path, *args):
    """Проверяет обычный разбор аргументов и отсутствие побочных эффектов."""
    root = tmp_path / "registry"
    monkeypatch.setattr(sys, "argv", ["gre", "--root", str(root), *map(str, args)])
    __main__.main()
    assert not root.exists()
    return json.loads(capsys.readouterr().out)


@pytest.mark.parametrize("kind", ["cr", "htg", "haar"])
def test_witness(monkeypatch, capsys, tmp_path, kind):
    data = _run(monkeypatch, capsys, tmp_path, "rings", 36, "--chords", kind)
    assert data["cr"]["diameter"] == 6
    verify.check(36, 3, 1, 0, data["chords"], (), data[kind]["diameter"])


def test_separated(monkeypatch, capsys, tmp_path):
    data = _run(monkeypatch, capsys, tmp_path, "rings", 15840)
    assert [data[kind]["diameter"] for kind in ("htg", "haar", "cr")] == [105, 106, 107]


def test_route(monkeypatch, capsys, tmp_path):
    data = _run(monkeypatch, capsys, tmp_path, "htg", 1, 12, 3, "--route", 0, 0, 0, 6)
    assert data["diameter"] == 4
    assert data["distance"] == sum(len(word) * count for word, count in data["blocks"])


def test_mean_and_classes(monkeypatch, capsys, tmp_path):
    data = _run(monkeypatch, capsys, tmp_path, "rings", 36, "--unique", "--mean", "--chords", "cr")
    assert len(data["htg"]["parameters"]) == 4
    assert data["cr"]["mean_distance"] == "118/35"
    assert data["cr"]["mean_steps"] == [7]
    assert [0, 7] in data["chords"]
    verify.check(36, 3, 1, 0, data["chords"], (), 6)


def test_polyhex(monkeypatch, capsys, tmp_path):
    data = _run(monkeypatch, capsys, tmp_path, "polyhex", 11, 4, 1, "--sphere", 2)
    htg = _run(monkeypatch, capsys, tmp_path, "htg", 4, 22, 6, "--profile", "--sphere", 2)
    assert data.pop("polyhex") == [11, 4, 1]
    assert htg.pop("htg") == [4, 22, 6]
    assert htg == data
    assert (data["wiener"], data["mean_distance"], data["ball"], data["sphere"]) == (21384, "162/29", 10, 6)
    with pytest.raises(ValueError, match="Радиус"):
        _run(monkeypatch, capsys, tmp_path, "polyhex", 11, 4, 1, "--sphere", -1)


@pytest.mark.parametrize(
    ("point", "expected"),
    [
        ((13, 4, 25, 24), 2),
        ((27, 24, 36, 1), 4),
        ((18, 8, 24, 24), 2),
        ((10, 4, 5, 17), 2),
        ((74, 19, 2, 2), 2),
        ((12, 4, 5, 4), 3),
        ((16, 5, 6, 2), 3),
        ((6, 5, 2, 6), 1),
        ((17, 6, 6, 5), 3),
    ],
)
def test_verified_construction(monkeypatch, capsys, tmp_path, point, expected):
    record = _run(monkeypatch, capsys, tmp_path, "construct", *point, "--edges")
    assert record["proved"] and record["base_proved"]
    assert verify.verify_record(record)["diameter"] == expected
    assert record["lower_bound"] == expected
