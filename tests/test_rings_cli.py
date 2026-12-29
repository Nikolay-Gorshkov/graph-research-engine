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
