"""Проверка состава импортов в новом интерпретаторе без порогов времени."""

import json
import subprocess
import sys
from pathlib import Path

import pytest


@pytest.mark.parametrize(
    "argv",
    ["wheel 4 3", "--root unused cylinder 4 3 2 4", "--root=unused block 4 3 2 4 2 8"],
)
def test_free_commands_skip_archive_and_planner(argv):
    script = """
import sys
from engine import __main__
__main__.main()
unused = {"engine.archive", "engine.control", "engine.report", "engine.planner"} & sys.modules.keys()
assert not unused, unused
"""
    result = subprocess.run(
        [sys.executable, "-B", "-c", script, *argv.split(), "--seconds", "0", "--json"],
        cwd=Path(__file__).resolve().parents[1],
        capture_output=True,
        text=True,
        timeout=30,
        check=True,
    )
    assert json.loads(result.stdout)["minimum"] == 1
