"""Команды свободной минимизации должны обходиться без реестра."""

import json
import subprocess
import sys
from pathlib import Path

import pytest

from engine import __main__, free_minimum
from engine.free_model import Spec
from engine.free_witness import check_graph


@pytest.mark.parametrize(
    "command",
    [
        "wheel 6 3",
        "cylinder 6 3 2 1",
        "block --n 4 --k 3 --w 2 --l 4 --c 2 --m 1",
    ],
)
def test_edges_without_database(tmp_path, command):
    root = tmp_path / "unused"
    result = subprocess.run(
        [sys.executable, "-m", "engine", "--root", str(root), *command.split(), "--edges"],
        cwd=Path(__file__).resolve().parents[1],
        capture_output=True,
        text=True,
        check=True,
        timeout=30,
    )
    assert not root.exists()
    data = json.loads(result.stdout)
    spec = Spec(**data["params"])
    assert data["stage"] == spec.stage
    assert data["scope"] == "free"
    assert data["proved"] and data["lb"] == data["ub"] == data["minimum"]
    assert check_graph(spec, data["edges"]) == data["minimum"]


def test_plain_answer(monkeypatch, capsys):
    monkeypatch.setattr(sys, "argv", "gre wheel --k 3 --n 6".split())
    __main__.main()
    out = capsys.readouterr().out
    assert "Минимальный диаметр колеса равен 2." in out
    assert len(out.strip().splitlines()) >= 2


def test_block_bounds_without_search(monkeypatch, capsys):
    monkeypatch.setattr(sys, "argv", "gre block 8 4 2 4 2 1 --json --seconds 0".split())
    __main__.main()
    data = json.loads(capsys.readouterr().out)
    assert data["minimum"] == 2 and data["checks"] == []


@pytest.mark.parametrize("seconds", [0, 0.125])
def test_unproved_has_own_exit_code(monkeypatch, capsys, seconds):
    def interrupted(p, **options):
        assert p == Spec(8, 4, 2, 4, 2, 1)
        assert options == {"seconds": seconds, "edges": False}
        return dict(
            proved=False,
            minimum=None,
            lb=2,
            ub=3,
            lower_reason="нижняя оценка",
            upper_reason="пример",
            stop="Исчерпано время",
        )

    monkeypatch.setattr(free_minimum, "minimize", interrupted)
    args = f"gre block 8 4 2 4 2 1 --seconds {seconds}".split()
    for machine in (False, True):
        monkeypatch.setattr(sys, "argv", args + (["--json"] if machine else []))
        with pytest.raises(SystemExit) as exc:
            __main__.main()
        assert exc.value.code == 3
        out = capsys.readouterr().out
        if machine:
            data = json.loads(out)
            assert not data["proved"] and data["minimum"] is None
            assert (data["lb"], data["ub"]) == (2, 3)
        else:
            assert "не установлен" in out
            assert "Нижняя граница 2" in out and "Верхняя граница 3" in out


@pytest.mark.parametrize(
    "command",
    [
        "wheel 6",
        "wheel 6 3 2 1",
        "wheel 6 3 --w 2",
        "wheel 6 3 --k 3",
        "wheel --n 6 --k 3 --n 8",
        "wheel --n 6",
        "wheel 5 3",
        "wheel 6 3 --seconds nan",
        "wheel 6 3 --seconds inf",
        "wheel 6 3 --seconds -1",
        "cylinder 6 3 1 0",
        "cylinder --n 6 --k 3 --w 2 --l 1 --m 1",
        "block 6 3 1 0 2 1",
        "block 6 3 2 1 1 0",
    ],
)
def test_invalid_arguments(monkeypatch, command):
    monkeypatch.setattr(sys, "argv", ["gre", *command.split()])
    with pytest.raises(SystemExit) as exc:
        __main__.main()
    assert exc.value.code == 2
