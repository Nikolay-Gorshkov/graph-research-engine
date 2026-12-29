"""Check the direct witnesses on both sides of the N=4L threshold."""

from itertools import pairwise

import pytest

from engine.free_full import full_edges
from engine.free_model import Spec
from engine.free_witness import check_graph


def _validate(n: int, quota: int, m: int) -> None:
    p = Spec(n, n - 1, 2, quota, 2, m)
    edges = full_edges(p)
    assert edges is not None
    assert len(edges) * 2 == p.size * p.degree
    assert all(x < y for x, y in pairwise(edges))
    expected = 3 if m == 1 and n > 4 * quota else 2
    if quota == n and m == 2 * n:
        expected = 1
    assert check_graph(p, edges) == expected


def test_single_matching_all_small_layer_degrees() -> None:
    for n in range(4, 21):
        for quota in range(1, n + 1):
            _validate(n, quota, 1)


def test_large_boundary_and_unequal_parts() -> None:
    for n in (63, 64, 65):
        for quota in (16, n // 2, (n + 1) // 2):
            _validate(n, quota, 1)


def test_multiple_matchings_including_complete_block() -> None:
    for n in range(4, 10):
        for quota in range(1, n + 1):
            for m in range(2, 2 * n + 1):
                _validate(n, quota, m)


@pytest.mark.parametrize(
    "p",
    [Spec(6, 5), Spec(6, 5, 2, 2), Spec(6, 3, 2, 1, 2, 1), Spec(6, 5, 3, 1, 2, 1), Spec(6, 5, 2, 1, 3, 1)],
)
def test_other_families_are_skipped(p: Spec) -> None:
    assert full_edges(p) is None
