"""Feasibility of every emitted upper bound, including parity boundaries."""

import pytest

from engine.free_model import Spec
from engine.free_seed import candidates
from engine.free_witness import check_graph


def _validate(p: Spec) -> None:
    seen = set()
    for edges in candidates(p):
        assert edges == sorted(set(edges))
        assert len(edges) * 2 == p.size * p.degree
        assert 1 <= check_graph(p, edges) < p.size
        key = tuple(edges)
        assert key not in seen
        seen.add(key)
    assert 1 <= len(seen) <= 6


def test_all_small_wheels() -> None:
    for n in range(4, 17):
        for k in range(3, n):
            if n * k % 2 == 0:
                _validate(Spec(n, k))


def test_all_small_external_quotas() -> None:
    for n in (4, 5, 6):
        for w in range(2, 6):
            for quota in range(1, n * (w - 1) + 1):
                if n * w * quota % 2 == 0:
                    _validate(Spec(n, n - 1, w, quota))


@pytest.mark.parametrize("n,w", [(4, 3), (4, 8), (5, 6), (7, 5)])
def test_complete_wheels_need_no_search_for_large_quotas(n: int, w: int) -> None:
    for quota in range(w - 1, n * (w - 1) + 1):
        if n * w * quota % 2 == 0:
            p = Spec(n, n - 1, w, quota)
            expected = 1 if quota == n * (w - 1) else 2
            assert check_graph(p, next(candidates(p))) == expected


@pytest.mark.parametrize(
    "p",
    [
        Spec(4, 3, 3, 1, 3, 1),
        Spec(6, 3, 5, 1, 7, 1),
        Spec(5, 4, 3, 2, 4, 1),  # odd cylinder size, unit quota
        Spec(5, 4, 3, 4, 4, 43),  # odd cylinder size, half-turn
        Spec(5, 4, 3, 2, 3, 2),  # odd total order
        Spec(7, 4, 2, 1, 3, 27),  # even size, odd quota with odd copy count
        Spec(4, 3, 2, 3, 2, 7),  # one below saturation at both levels
        Spec(4, 3, 3, 8, 3, 24),  # complete block
        Spec(8, 3, 4, 1, 8, 1),  # 256 vertices
    ],
)
def test_blocks(p: Spec) -> None:
    _validate(p)


def test_repeatable_and_independent() -> None:
    p = Spec(8, 3, 3, 3, 3, 3)
    expected = list(candidates(p))
    stream = candidates(p)
    first = next(stream)
    assert first == expected[0]
    first.clear()
    assert list(stream) == expected[1:]
