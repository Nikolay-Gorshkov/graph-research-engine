"""Проверки поиска систем троек через независимые графы окрестностей."""

from itertools import permutations

import pytest

from engine.layer_cyclic import _catalog, cyclic
from engine.layer_design import _representatives, _search, _tripling, applies, complement_cycles, design
from research.critical_layers import link_sizes, partitions, systems


def test_parameters_and_cycles():
    assert applies(6, 3, 4, 1)
    assert not applies(6, 3, 4, 2)
    assert not applies(4, 1, 3, 1)
    assert not applies(8, 3, 5, 1)
    assert not applies(8, 5, 4, 1)
    adj = [set(range(10)) - {i} for i in range(10)]
    for cycle in ((6, 0, 7, 3, 9, 2), (5, 4, 1, 8)):
        for i, j in zip(cycle, cycle[1:] + cycle[:1]):
            adj[i].remove(j)
            adj[j].remove(i)
    assert complement_cycles(adj) == ((1, 4, 5, 8), (0, 6, 2, 9, 3, 7))
    with pytest.raises(ValueError):
        complement_cycles([{1}, {0}])
    with pytest.raises(ValueError):
        design((2, 4))


def test_cache_order_and_unknown():
    assert design([12, 4]) is design((4, 12))
    assert design((3, 3)) == ()
    assert design((90,)) is None
    assert _search((6, 2), 1) is None
    assert _search((6, 2), 100)


def test_against_unpruned_enumeration():
    for w in range(4, 8):
        for sizes in partitions(w - 1):
            triples = _search(sizes, 1000)
            assert triples is not None
            expected = {tuple(sorted(t)) for t in systems(w, sizes)}
            assert bool(design(tuple(2 * s for s in sizes))) == bool(expected)
            assert (tuple(sorted(triples)) in expected) if expected else triples == ()


def test_stabilizer_orbits():
    # 2-цикл представляет два параллельных ребра. Проверяем все перестановки,
    # сохраняющие смежность и каждую отмеченную вершину.
    for sizes in ((2, 2), (3, 3), (2, 4), (6,)):
        labels = range(1, 1 + sum(sizes))
        edges = set()
        first = 1
        for n in sizes:
            edges.update((first + i, first + (i + 1) % n) for i in range(n))
            first += n
        edges |= {(b, a) for a, b in edges}
        group = []
        for perm in permutations(labels):
            p = (0, *perm)
            if all((p[a], p[b]) in edges for a, b in edges):
                group.append(p)
        for fixed in range(0, 1 << (len(labels) + 1), 2):
            stabilizer = [p for p in group if all(p[i] == i for i in labels if fixed >> i & 1)]
            mask = _representatives(sizes, fixed)
            for i in labels:
                orbit = {p[i] for p in stabilizer}
                assert sum(mask >> v & 1 for v in orbit) == 1


def test_cli_all_link_types():
    positive = {
        4: {(3,)},
        6: {(5,)},
        7: {(2, 2, 2), (6,)},
        9: {(2, 2, 2, 2), (2, 6), (8,)},
        10: {(9,)},
        12: {
            (2, 2, 2, 2, 3),
            (2, 3, 3, 3),
            (2, 3, 6),
            (2, 4, 5),
            (2, 9),
            (3, 4, 4),
            (3, 8),
            (4, 7),
            (5, 6),
            (11,),
        },
    }
    for w in range(4, 13):
        for sizes in partitions(w - 1):
            triples = design(tuple(2 * s for s in sizes))
            if sizes in positive.get(w, set()):
                assert triples and len(triples) == w * (w - 1) // 3
                assert all(link_sizes(w, triples, i) == sizes for i in range(w))
            else:
                assert triples == ()


def test_one_cycle_native_range():
    for w in range(4, 46):
        triples = design((2 * (w - 1),))
        if w % 3 == 2:
            assert triples == ()
        else:
            assert triples and len(triples) == w * (w - 1) // 3
            assert all(link_sizes(w, triples, i) == (w - 1,) for i in range(w))


def test_cyclic_catalog():
    # При W=9 циклический подкласс пуст, однако общая задача разрешима.
    assert cyclic((2, 6)) is None
    assert design((4, 12))
    assert _catalog(13, limit=1) == {}
    for w in range(4, 46):
        for sizes in _catalog(w):
            triples = design(tuple(2 * s for s in sizes))
            assert triples and len(triples) == w * (w - 1) // 3
            assert all(link_sizes(w, triples, i) == sizes for i in range(w))


def test_tripling():
    # W=18 не допускает циклической системы. Любой делитель 6 задаёт сдвиг.
    for q in (1, 2, 3, 6):
        sizes = tuple(sorted((5,) + (12 // q,) * q))
        triples = design(tuple(2 * d for d in sizes))
        assert triples and all(link_sizes(18, triples, i) == sizes for i in range(18))
    # Внутренний тип (2, 4) невозможен при v=7, однако внешний (2, 4, 14)
    # допускает циклическую систему. Неудача утроения не является запретом.
    assert _tripling((2, 4, 14)) is None
    assert design((4, 8, 28))
