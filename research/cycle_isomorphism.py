"""Изолированное сравнение isomorphism с e8807e4. Из корня репозитория запустить

    .venv/bin/python -B research/cycle_isomorphism.py

Сравниваем функции без кэша. В e8807e4 сам transfer не запускался при N>10.
Все времена CPU в наносекундах, без построения входов и проверки выходов.
"""

import ast
import gc
import inspect
import json
import platform
import subprocess
import sys
from itertools import combinations
from pathlib import Path
from statistics import median
from time import process_time_ns

import networkx

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))

from engine.codec import pairs, ring
from engine.solver import canonical, isomorphism


def baseline(n, h1, h2):
    """Тело isomorphism из e8807e4. Перед опытом сверяется с Git."""
    import networkx as nx

    a = nx.Graph(ring(n) + h1)
    b = nx.Graph(ring(n) + h2)
    if sorted(nx.triangles(a).values()) != sorted(nx.triangles(b).values()):
        return None
    g = nx.algorithms.isomorphism.GraphMatcher(a, b)
    return tuple(g.mapping[i] for i in range(n)) if g.is_isomorphic() else None


def verify_baseline():
    """Проверяет идентичность операторов функции базы без исполнения внешнего кода."""
    root = Path(__file__).resolve().parents[1]
    source = subprocess.check_output(["git", "show", "e8807e4:engine/solver.py"], cwd=root, text=True)
    original = next(
        f for f in ast.parse(source).body if isinstance(f, ast.FunctionDef) and f.name == "isomorphism"
    )
    copy = ast.parse(inspect.getsource(baseline)).body[0]
    assert [ast.dump(s) for s in original.body[1:]] == [ast.dump(s) for s in copy.body[1:]]


def wheel(n, *cycles):
    """Строит канонические хорды по заданным обходам циклов дополнения."""
    edges = set(combinations(range(n), 2)) - set(ring(n))
    for cycle in cycles:
        for i, j in zip(cycle, cycle[1:] + cycle[:1], strict=True):
            edges.remove((min(i, j), max(i, j)))
    return canonical(n, 1, edges, ())[0]


def sample(n, h1, h2, expected):
    """Измеряет пять запусков с чередованием порядка и проверкой каждой биекции."""
    functions = dict(base=baseline, cycles=isomorphism.__wrapped__)
    runs = {name: [] for name in functions}
    for turn in range(6):
        for name in reversed(functions) if turn % 2 else functions:
            gc.collect()
            start = process_time_ns()
            phi = functions[name](n, h1, h2)
            elapsed = process_time_ns() - start
            assert (phi is not None) == expected
            if expected:
                assert sorted(phi) == list(range(n))
                assert pairs((phi[i], phi[j]) for i, j in ring(n) + h1) == pairs(ring(n) + h2)
            if turn:
                runs[name].append(elapsed)
    ratio = median(runs["base"]) / median(runs["cycles"])
    return dict(n=n, isomorphic=expected, cpu_ns=runs, median_ratio=round(ratio, 2))


def main():
    """Сравнивает C_N с другим размеченным C_N и с двумя циклами C_(N/2)."""
    if not __debug__:
        raise RuntimeError("Нужны включённые проверки assert")
    verify_baseline()
    rows = []
    for n in (8, 10, 12, 16, 20, 24):
        cycle = list(range(0, n, 2)) + list(range(n - 5, 0, -2)) + [n - 1, n - 3]
        source = wheel(n, cycle)
        cycle[1], cycle[2] = cycle[2], cycle[1]
        other = wheel(n, cycle)
        assert source != other
        rows.append(sample(n, source, other, True))
        split = wheel(n, list(range(0, n, 2)), list(range(1, n, 2)))
        rows.append(sample(n, source, split, False))
    info = dict(
        python=platform.python_version(),
        machine=platform.machine(),
        system=platform.system(),
        networkx=networkx.__version__,
        baseline="e8807e4",
        rows=rows,
    )
    print(json.dumps(info, indent=2))


if __name__ == "__main__":
    main()
