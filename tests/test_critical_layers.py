"""Независимые проверки критерия расстояния три, счёта орбит и общих оценок."""

from collections import Counter
from itertools import combinations, product

from engine.rules import group_possible
from research.critical_layers import (
    capacity_audit,
    count_orbits,
    cubic_contradiction,
    cubic_graphs,
    direct_four,
    fixed,
    link_sizes,
    measure,
    partitions,
    systems,
    upper_bound,
)


def test_capacity_vectors():
    assert capacity_audit(group_possible) == 420495


def test_cubic_obstruction():
    assert Counter(cubic_contradiction(g) for g in cubic_graphs()) == {
        (1, "over"): 361,
        (2, "over"): 96,
        (1, "under"): 24,
        (2, "under"): 72,
    }


def test_small_complete_criterion():
    expected = {(4, (3,)): 1, (6, (5,)): 1, (7, (2, 2, 2)): 2, (7, (6,)): 2}
    for w in range(4, 8):
        for sizes in partitions(w - 1):
            values = [measure(w, t) for t in systems(w, sizes)]
            assert values == [3] * expected.get((w, sizes), 0)
        for shape in partitions(2 * (w - 1), 3):
            assert upper_bound(w, shape) in (3, 4)


def test_layer_classes():
    assert count_orbits(4, (3,)) == direct_four() == (20736, 885)
    assert count_orbits(6, (5,)) == (768000000, 1066800)
    assert count_orbits(7, (6,)) == (550376570880, 109201704)
    assert count_orbits(7, (2, 2, 2)) == (605145439338041840762880, 120068539551198778368)
    assert count_orbits(7, (2, 4)) == (0, 0)


def test_six_transitions():
    t = tuple(combinations(range(4), 3))
    assert Counter(measure(4, t, f) for f in product((False, True), repeat=6)) == {3: 1, 4: 63}


def test_doubled_parity_and_short_orbit():
    # Три удвоенные тройки и трансверсали ненулевой суммы по модулю 3.
    blocks = [tuple(range(a, a + 3)) for a in range(0, 9, 3)]
    t = 2 * blocks + [p for p in product(*blocks) if sum(p) % 3]
    assert all(link_sizes(9, t, a) == (2, 6) for a in range(9))
    perm = tuple(3 * (a // 3) + (a + 1) % 3 for a in range(9))
    assert fixed(t, 96, perm) == 96**3
    assert fixed(t, 96, tuple(range(9))) == 96**9 * 4**3
    assert fixed(t, 96, (1, 0, *range(2, 9))) == 0
    pairs = list(combinations(range(9), 2))
    for signs in product((0, 1), repeat=3):
        flips = [a // 3 != b // 3 for a, b in pairs]
        for pair, sign in zip(combinations(blocks[0], 2), signs):
            flips[pairs.index(pair)] = sign
        assert measure(9, t, flips) == 3 + sum(signs) % 2


def test_twelve_witnesses():
    from engine.layer_design import design

    impossible = {(2, 2, 2, 5), (2, 2, 3, 4), (2, 2, 7), (3, 3, 5)}
    for sizes in partitions(11):
        t = design(tuple(2 * d for d in sizes))
        if sizes in impossible:
            assert t == ()
        else:
            assert t and measure(12, t) == 3
