"""Проверка пороговых задач и сертификатов без доступа к архиву экспериментов."""

import json
import zlib

import pytest

from engine import _native
from engine.sat import replay, solve


def checked(*args, expected, **kwargs):
    """Решает пороговую задачу и повторяет проверку полученного свидетельства.

    @param expected Ожидаемый статус разрешимости.
    @param args Аргументы вызова.
    @param kwargs Именованные аргументы вызова.
    """
    result = solve(*args, ms=1500, **kwargs)
    assert result["status"] == expected
    assert result["artifact"]
    json.dumps(result["stats"])
    proof = replay(result["artifact"])
    assert proof["verified"] and proof["status"] == expected
    assert proof["chords"] == result["chords"] and proof["external"] == result["external"]
    if expected == "UNSAT":
        assert proof["stats"]["rup_steps"] >= 1
    return proof


@pytest.mark.parametrize(
    "n,k", [(n, k) for n in range(4, 9) for k in range(3, n) if n * k % 2 == 0] + [(10, 3)]
)
def test_against_burnside(n, k):
    """Сопоставляет разрешимость с независимым подсчётом.

    @param n Число вершин в колесе.
    @param k Степень вершины внутри колеса.
    """
    for threshold in (1, 2, 3):
        count = _native.burnside(n, k, 1, 0, [], threshold)["classes"]
        verified = checked(n, k, target=threshold, expected="SAT" if count else "UNSAT")
        assert verified["stats"]["kind"] == "P"


@pytest.mark.parametrize(
    "h,expected",
    [
        ([(0, 3), (1, 4), (2, 5)], "UNSAT"),
        ([(2, 0), (1, 4), (3, 5)], "SAT"),
    ],
)
def test_parent_changes_minimum(h, expected):
    """Сравнивает ответы для разных фиксированных оснований.

    @param h Хорды фиксированного колеса в локальной нумерации.
    @param expected Ожидаемый статус разрешимости.
    """
    proof = checked(6, 3, 2, 1, h, cap=1, target=2, expected=expected)
    assert proof["stats"]["kind"] == "R"
    assert bool(_native.burnside(6, 3, 2, 1, h, 2)["classes"]) == (expected == "SAT")


def test_joint_common_chords_and_capacity():
    """Проверяет единый набор хорд и ёмкость внешних связей."""
    p = 8, 3, 2, 1
    checked(*p, cap=1, target=3, expected="UNSAT")
    checked(*p, cap=2, target=2, expected="UNSAT")
    proof = checked(*p, cap=2, target=3, expected="SAT")
    assert proof["stats"]["kind"] == "Q"
    assert len(proof["chords"]) == 4 and len(proof["external"]) == 8
    for target in [4, 5]:
        checked(*p, cap=2, target=target, expected="SAT")


@pytest.mark.parametrize(
    "w,l,t,expected",
    [
        (3, 1, 2, "UNSAT"),
        (3, 1, 3, "SAT"),
        (3, 8, 1, "SAT"),
        (2, 2, 2, "SAT"),
        (2, 3, 1, "UNSAT"),
        (2, 4, 1, "SAT"),
    ],
)
def test_more_wheels_and_general_quotas(w, l, t, expected):
    """Проверяет пороги на нескольких слоях и при разных квотах.

    @param w Число одинаковых слоёв.
    @param l Внешняя степень вершины в цилиндре.
    @param t Порог диаметра.
    @param expected Ожидаемый статус разрешимости.
    """
    checked(4, 3, w, l, None, 1, t, expected=expected)
    checked(4, 3, w, l, [(0, 2), (1, 3)], target=t, expected=expected)


def test_partial_results_are_unknown():
    """Требует статуса UNKNOWN при незавершённом расчёте."""
    for result in [solve(8, 3, 2, 1, ms=0), solve(8, 3, 2, 1, conflicts=1), solve(130, 3)]:
        assert result["status"] == "UNKNOWN"
        assert not result["artifact"] and not result["chords"] and not result["external"]
        assert result["stats"]["reason"]


def test_replay_corruption():
    """Выявляет подмену в сохранённом свидетельстве."""

    def pack(data):
        """Упаковывает изменённые поля для повторной проверки."""
        return b"GRE-SAT1\n" + zlib.compress(json.dumps(data).encode())

    proof = solve(10, 3)["artifact"]
    with pytest.raises(ValueError):
        replay(proof[:-1])
    payload = json.loads(zlib.decompress(proof[9:]))
    payload["proof"] = ["0"]
    assert replay(pack(payload))["status"] == "UNKNOWN"
    payload["clauses"].append([])
    with pytest.raises(ValueError):
        replay(pack(payload))
    model = solve(8, 3)["artifact"]
    payload = json.loads(zlib.decompress(model[9:]))
    payload["assignment"] = []
    assert not replay(pack(payload))["verified"]


@pytest.mark.parametrize(
    "args",
    [
        (7, 3),
        (4, 4),
        (3, 2),
        (4, 3, 1, 1),
        (6, 3, 2, 1, []),
        (4, 3, 2, 1, [(0, 2), (2, 0)]),
        (4, 3, 2, 1, [(1, 2), (1, 3)]),
        (4, 3, 2, 1, None, 0),
        (4, 3, 3, 9),
    ],
)
def test_reject_invalid(args):
    """Проверяет недопустимые параметры запроса.

    @param args Аргументы вызова.
    """
    with pytest.raises(ValueError):
        solve(*args)
