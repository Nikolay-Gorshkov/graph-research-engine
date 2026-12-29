"""Проверка всех конструкций циклического каталога независимо от поиска.

Из корня репозитория запустить .venv/bin/python -m research.check_layer_design.
Ключ --jsonl печатает сами проверенные свидетельства, по одной строке на тип.
"""

import argparse
import json
from collections import Counter
from itertools import combinations
from time import perf_counter
from unittest.mock import patch

from engine.layer_cyclic import _catalog, cyclic
from engine.layer_design import _design, design
from research.critical_layers import partitions


def verify(w, sizes, triples):
    """Проверяет кратности пар и независимо объединяет компоненты каждой окрестности."""
    if len(triples) != w * (w - 1) // 3:
        raise ValueError(f"W={w}, неверное число троек для {sizes}")

    roots = [list(range(w)) for _ in range(w)]
    pairs = Counter()

    def root(i, j):
        while j != roots[i][j]:
            j = roots[i][j]
        return j

    for a, b, c in triples:
        if not 0 <= a < b < c < w:
            raise ValueError(f"W={w}, недопустимая тройка {(a, b, c)}")
        pairs.update(((a, b), (a, c), (b, c)))
        for i, j, k in ((a, b, c), (b, a, c), (c, a, b)):
            roots[i][root(i, j)] = root(i, k)
    if any(pairs[p] != 2 for p in combinations(range(w), 2)):
        raise ValueError(f"W={w}, нарушена кратность пары для {sizes}")
    for i in range(w):
        count = Counter(root(i, j) for j in range(w) if j != i)
        if tuple(sorted(count.values())) != sizes:
            raise ValueError(f"W={w}, неверный тип при i={i}, ожидался {sizes}")


def compare_tripling():
    """Выключает только утроение и сравнивает одинаковые упорядоченные входы."""
    cases = []
    for v in range(3, 16):
        if v % 3 != 2:
            for inner in partitions(v - 1):
                for q in range(1, v + 1):
                    if v % q == 0:
                        types = tuple(sorted(inner + (2 * v // q,) * q))
                        cases.append((3 * v, types))

    def measure():
        _catalog.cache_clear()
        _design.cache_clear()
        rows = []
        for w, sizes in cases:
            lengths = tuple(2 * d for d in sizes)
            start = perf_counter()
            result = design(lengths)
            elapsed = perf_counter() - start
            if result:
                verify(w, sizes, result)
            status = "yes" if result else "no" if result == () else "unknown"
            rows.append((status, elapsed))
        return rows

    with patch("engine.layer_design._tripling", lambda _: None):
        old = measure()
    new = measure()
    pairs = list(zip(cases, old, new, strict=True))
    for (w, sizes), (left, _), (right, _) in pairs:
        if left != right and (left, right) != ("unknown", "yes"):
            raise ValueError(f"W={w}, {sizes}, недопустимое изменение {left} -> {right}")
    for left, right in sorted({(x[0], y[0]) for _, x, y in pairs}):
        rows = [(w, a, b) for (w, _), (x, a), (y, b) in pairs if (x, y) == (left, right)]
        print(
            json.dumps(
                dict(
                    before=left,
                    after=right,
                    count=len(rows),
                    by_w=Counter(w for w, _, _ in rows),
                    seconds_before=round(sum(a for _, a, _ in rows), 5),
                    seconds_after=round(sum(b for _, _, b in rows), 5),
                    worst_change=round(max(b - a for _, a, b in rows), 5),
                )
            )
        )


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--jsonl", action="store_true", help="Выдать все построенные системы")
    parser.add_argument("--tripling", action="store_true", help="Сравнить с отключённым утроением")
    args = parser.parse_args()
    if args.tripling:
        return compare_tripling()
    counts = {}
    for w in range(4, 46):
        catalog = _catalog(w)
        for sizes in sorted(catalog):
            triples = cyclic(sizes)
            verify(w, sizes, triples)
            if design(tuple(2 * d for d in sizes)) != triples:
                raise ValueError(f"W={w}, система не попала в основной алгоритм для {sizes}")
            if args.jsonl:
                print(json.dumps(dict(w=w, sizes=sizes, triples=triples), separators=(",", ":")))
        counts[w] = len(catalog)
    if not args.jsonl:
        print(json.dumps(dict(total=sum(counts.values()), by_w=counts)))


if __name__ == "__main__":
    main()
