"""Независимо проверяем все совмещения двух проекций внешних циклов."""

from itertools import product

from engine.free_factors import excluded
from engine.free_fallback import _graphs
from engine.free_model import Spec


def _links(cycle):
    n = len(cycle)
    for offset, sign in product(range(n), (-1, 1)):
        yield [(v, cycle[(offset + sign * i + t) % n]) for i, v in enumerate(cycle) for t in (0, 1)]


def test_free_pair_exclusion():
    p = Spec(12, 3, 2, 2)
    assert excluded(p)
    for other in (Spec(12, 3), Spec(12, 3, 2, 3), Spec(12, 3, 2, 2, 2, 1)):
        assert not excluded(other)
    wheels = survivors = checked = 0
    for edges in _graphs(p=Spec(12, 3), deadline=None):
        wheels += 1
        balls = [1 << i for i in range(12)]
        for u, v in edges:
            balls[u] |= 1 << v
            balls[v] |= 1 << u
        far = []
        for row in balls:
            reached = 0
            for i in range(12):
                if row >> i & 1:
                    reached |= balls[i]
            far.append(4095 ^ reached)
        if any(row.bit_count() != 2 for row in far):
            continue
        survivors += 1
        unused = 4095
        cycles = []
        while unused:
            cycle = []
            todo = unused
            while todo:
                u = todo.bit_length() - 1
                cycle.append(u)
                unused ^= 1 << u
                todo = unused & far[u]
            cycles.append(cycle)
        assert len(cycles) == len(set(map(len, cycles)))
        for parts in product(*map(_links, cycles)):
            checked += 1
            rows = [0] * 12
            for part in parts:
                for u, v in part:
                    for i in range(12):
                        if balls[u] >> i & 1:
                            rows[i] |= 1 << v
                    rows[u] |= balls[v]
            assert min(rows) < 4095
    assert (wheels, survivors, checked) == (3326, 24, 2832)
