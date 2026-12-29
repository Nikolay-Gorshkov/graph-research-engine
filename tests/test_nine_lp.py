"""Контроль доказательств для h(X,Y)≥4 при W=6, m=9."""

import gzip
import json

import pytest

from research import check_nine, check_nine_lp


def test_uniform_diagrams():
    assert check_nine.check() == {0: 1, 2: 15, 4: 45, 6: 15}


def test_unbalanced_certificates():
    assert check_nine_lp.check() == (5, 2228, 45)


def test_invalid_sign_and_missing_proof(tmp_path):
    with gzip.open(check_nine_lp.DATA, "rt", encoding="ascii") as f:
        data = json.load(f)
    system = check_nine_lp._System(False)
    weights = data["common"][0].copy()
    weights[system.eq] = -1
    with pytest.raises(ValueError, match="Отрицательный"):
        system.cut(weights)
    # Нулевой вектор даёт равенство, которого недостаточно для исключения.
    code = data["cover"][0]
    assert code
    data["common"][(code - 1) // 720] = [0] * len(weights)
    broken = tmp_path / "zero.json.gz"
    broken.write_bytes(gzip.compress(json.dumps(data).encode("ascii"), mtime=0))
    with pytest.raises(ValueError, match="не исключил"):
        check_nine_lp.check(broken)


def test_capacity_with_repeated_colors():
    # Вершина слоя 0 имеет оба перехода к одному цвету слоя 1.
    a = (0, 2, 0, 1, 1, 1)
    b = (1, 0, 2, 1, 1, 0)
    assert check_nine_lp._capacity(0, 1, (a, 1), (b, 2)) == [0, 1, 2, 1, 1, 0]
    assert check_nine_lp._capacity(0, 1, (a, -1), (b, 2)) == [0, 0, 2, 1, 1, 0]
    assert not check_nine_lp._allowed((a, 1), 1, 1)
