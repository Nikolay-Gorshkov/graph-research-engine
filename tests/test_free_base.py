"""Разделение безусловной задачи и оптимизации при оптимальном H."""

import pytest

from engine import evidence, rules, solver, unequal_groups


@pytest.mark.parametrize("r", [3, 5, 7])
def test_choice(r):
    m = (r + 3) // 2
    n, k, w = m * r * r, (m - 1) * r, m + 1
    args = n, k, w, 1
    optimum = solver.construct(*args, include_edges=True)
    relaxed = solver.construct(*args, include_edges=True, free_base=True)
    assert optimum["proved"] and optimum["base_proved"]
    assert (optimum["base_diameter"], optimum["diameter"]) == (2, 4)
    assert relaxed["scope"] == "free" and relaxed["proved"] and not relaxed["base_proved"]
    assert (relaxed["base_diameter"], relaxed["diameter"]) == (3, 3)
    assert rules.bound(*args, 2, disabled={"square_groups"})[0] == 3
    assert rules.bound(*args, 3)[0] == 3
    # Второе основание в области действия безусловного запрета не лежит.
    assert rules.bound(*args, 3, relaxed["chords"])[0] == 3
    assert rules.bound(*args, None, optimum["chords"])[0] == 4
    cert = next(step for step in optimum["certificate"] if step["id"] == "square_groups")
    task = dict(zip("nkwl", args, strict=True))
    evidence._formula(task, cert, None, 2, {})
    with pytest.raises(ValueError):
        evidence._formula(task, cert, None, 3, {})
    with pytest.raises(ValueError):
        evidence._formula(task, {**cert, "cap": 3}, relaxed["chords"], 3, {})


def test_group_profiles():
    assert rules.bound(48, 7, 4, 1, disabled={"group_profiles"})[0] == 3
    for free in (False, True):
        sample = solver.construct(48, 7, 4, 1, free_base=free)
        assert sample["proved"] and sample["diameter"] == 4
        assert sample["base_diameter"] == 3
        assert any(c["id"] == "group_profiles" for c in sample["certificate"])
    with pytest.raises(ValueError):
        solver.construct(26, 13, 7, 6, fixed_bipartite=True, free_base=True)
    assert unequal_groups.four_candidate(16, 6, 5) is None
