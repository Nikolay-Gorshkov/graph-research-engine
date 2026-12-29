"""Контроль поперечных связей, явного цикла и полного профиля расстояний."""

import pytest

from engine import group_lift, solver, vertical
from research.check_groups import _matching, _profile, _wheel


@pytest.mark.parametrize("r", [8, 16, 32, 64, 128])
def test_transversals(r):
    """В частности, проверяем порядки за пределом NW≤4096."""
    shifts = vertical._shifts(r)
    colors = 0, r // 2, r // 2 + 1
    for (i, j), values in shifts.items():
        delta = colors[i] ^ colors[j]
        assert len(values) == len(set(values)) == r // 2
        assert {0, 2} <= set(values)
        assert {v ^ delta for v in values} == set(range(r)) - set(values)
        assert {x ^ y for x in values for y in values} == set(range(r)) - {delta}


@pytest.mark.parametrize("r", [8, 16])
def test_explicit_cycle(r):
    n = 3 * r * r
    mul = vertical._products(r, group_lift._binary_field(r)[1])
    assert mul[r // 2][r // 2] == (r // 2) ^ 2
    cycle = vertical._cycle(r, mul)
    assert sorted(cycle) == list(range(n))
    colors = 0, r // 2, r // 2 + 1
    shifts = vertical._shifts(r)
    for a, b in zip(cycle, cycle[1:] + cycle[:1]):
        i, x, y = a // (r * r), a // r % r, a % r
        j, z, t = b // (r * r), b // r % r, b % r
        if i == j:
            assert x != z and y ^ t == mul[x][z] ^ colors[i]
        else:
            assert x == z and y ^ t in shifts[min(i, j), max(i, j)]


@pytest.mark.parametrize(
    "r,base,profile",
    [
        (8, [1536, 16800], [6528, 77936, 123472, 86592]),
        (16, [12288, 282240], [50688, 1214944, 1974560, 1476864]),
    ],
)
def test_vertical(r, base, profile):
    n, k = 3 * r * r, 2 * r
    h, e = vertical.candidate(n, k, 4)
    assert group_lift.optimal(n, k, 4) == (h, e)
    rows = _wheel(n, k, h)
    partner = _matching(n, 4, e)
    assert _profile(rows) == base
    assert _profile(rows, partner) == profile
    result = solver.construct(n, k, 4, 1)
    assert result["proved"] and result["base_proved"]
    assert result["base_diameter"] == 2 and result["diameter"] == 4


def test_unsupported():
    for params in ((48, 8, 4), (243, 18, 4), (192, 17, 4), (193, 16, 4), (192, 16, 5)):
        assert vertical.candidate(*params) is None
