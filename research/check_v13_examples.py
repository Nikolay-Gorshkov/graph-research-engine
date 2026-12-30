"""Воспроизведение примеров §2.5 и §4.7 по спискам рёбер."""

import json
from collections import Counter

import networkx as nx

from engine.free_model import Spec
from engine.free_study import study
from engine.free_wheel import binary_chords
from research.check_v13_random import inspect


def compare_wheels():
    chords = {
        "opposites": [(i, i + 11) for i in range(11)],
        "binary": binary_chords(22),
        "figure4": [
            (0, 5),
            (1, 17),
            (2, 13),
            (3, 9),
            (4, 19),
            (6, 12),
            (7, 18),
            (8, 15),
            (10, 21),
            (11, 16),
            (14, 20),
        ],
    }
    profiles = {}
    for key, pairs in chords.items():
        edges = list(nx.cycle_graph(22).edges()) + pairs
        diameter = inspect((22, 3, 1, 0, 1, 0), edges)
        distances = nx.all_pairs_shortest_path_length(nx.Graph(edges))
        hist = Counter(d for u, row in distances for v, d in row.items() if u < v)
        if sum(hist.values()) != 231 or max(hist) != diameter:
            raise ValueError("Нарушена полнота подсчёта пар")
        profiles[key] = dict(chords=pairs, counts=[hist[i] for i in range(1, 7)], diameter=diameter)
    return profiles


def joint_example():
    result = study(Spec(12, 5, 3, 2, 2, 3), edges=True, sequential=True)
    full = result["stages"][-1]["edges"]
    measured = []
    for row in result["stages"]:
        width = row["vertex_count"]
        sub = [(u, v) for u, v in full if max(u, v) < width]
        params = tuple(row["params"][name] for name in "nkwlcm")
        measured.append(inspect(params, sub))
        if measured[-1] != row["minimum"] or len(sub) != row["edge_count"]:
            raise ValueError("Расхождение на вложенном графе")
    if result["joint"] != "proved" or measured != [2, 3, 2]:
        raise ValueError("Не подтверждено совместное достижение")
    return dict(params=[12, 5, 3, 2, 2, 3], diameters=measured, block_edges=full)


if __name__ == "__main__":
    print(json.dumps(dict(wheels=compare_wheels(), joint=joint_example()), ensure_ascii=False))
