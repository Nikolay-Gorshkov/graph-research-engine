"""Проверка подъёма на всех типах дополнений при 4≤W≤12 и одном цикле при 13≤W≤45.

Запуск из корня репозитория

    .venv/bin/python -B research/check_layer_lift.py

Проверяются свидетели и диаметры, а не полнота поиска систем троек.
"""

import sys
from collections import Counter
from pathlib import Path

import networkx as nx

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))

from engine import _native as core
from engine import layer_lift
from engine.codec import all_edges, pairs, ring


def partitions(n, least=3):
    """Перечисляет все неубывающие разбиения на длины простых циклов."""
    if not n:
        yield ()
    for i in range(least, n + 1):
        for tail in partitions(n - i, i):
            yield (i, *tail)


def wheel(parts):
    """Строит одно размеченное основание для каждого типа по доказательству Дирака."""
    n = sum(parts)
    graph = nx.complement(nx.disjoint_union_all([nx.cycle_graph(m) for m in parts]))
    order = list(range(n))
    for _ in range(n):
        bad = next((i for i in range(n) if not graph.has_edge(order[i], order[i - 1])), None)
        if bad is None:
            break
        order = order[bad:] + order[:bad]
        cut = next(
            i
            for i in range(1, n - 1)
            if graph.has_edge(order[-1], order[i]) and graph.has_edge(order[0], order[i + 1])
        )
        order[: cut + 1] = reversed(order[: cut + 1])
    edges = set(pairs((order.index(i), order.index(j)) for i, j in graph.edges()))
    assert set(ring(n)).issubset(edges)
    return tuple(sorted(edges - set(ring(n))))


def main():
    """Сверяет малые подъёмы с NetworkX, большие с нативным пересчётом расстояний."""
    if not __debug__:
        raise RuntimeError("Нужны включённые проверки assert")
    total = Counter()
    for w in range(4, 13):
        n, k = 2 * w - 2, 2 * w - 5
        counts = Counter()
        for parts in partitions(n):
            h = wheel(parts)
            e, stats = layer_lift.construct(n, k, w, h)
            assert stats["cycles"] == parts and stats["design"] != "unknown"
            assert sorted(x for pair in e for x in pair) == list(range(n * w))
            assert all(i // n != j // n for i, j in e)
            graph = nx.Graph(all_edges(n, w, h, e))
            assert len(graph) == w * n and all(degree == k + 1 for _, degree in graph.degree)
            d = nx.diameter(graph)
            assert d == 3 + (stats["design"] == "impossible"), (parts, stats, d)
            counts[d] += 1
        print(f"W={w}, D=3 у {counts[3]}, D=4 у {counts[4]}")
        total.update(counts)
    print(f"NetworkX проверил {total.total()} типов, D=3 у {total[3]}, D=4 у {total[4]}")
    for w in range(13, 46):
        n, k = 2 * w - 2, 2 * w - 5
        h = tuple(core.search(n, k, 1, 0, (), (), 0, 2, 0, 0, b"", {})["chords"])
        e, stats = layer_lift.construct(n, k, w, h)
        assert stats["cycles"] == (n,)
        assert sorted(x for pair in e for x in pair) == list(range(n * w))
        assert all(i // n != j // n for i, j in e)
        d = core.diameter(n * w, all_edges(n, w, h, e), "auto")
        assert d == 3 + (w % 3 == 2), (w, d)
    print("Ядро проверило 33 конструкции с дополнением C_N при 13≤W≤45")


if __name__ == "__main__":
    main()
