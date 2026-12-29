"""Сверка посылок DFS и контрольных точек с отдельной сборкой e8807e4.

Запуск из собранного GRE через Python без -O.
Для повторения на прежней версии передайте --baseline <путь к собранной базе>.
"""

import argparse
import hashlib
import json
import sys
from itertools import cycle
from pathlib import Path

# SHA-256 всех заданий и посылок из нативного модуля базового коммита.
REFERENCE = "771c982f60dd71479308453c8accbc1333f30edded81af347d964e0cf7f2026f"


def group(n, edges):
    """Прямое действие D_N без использования ленты циклических смещений."""
    counts = 0
    best = None
    for step in (1, -1):
        for start in range(n):
            image = []
            for u, v in edges:
                x = (start + step * u) % n
                y = (start + step * v) % n
                image.append((min(x, y), max(x, y)))
            image.sort()
            if best is None or image < best:
                best = image
                counts = 1
            elif image == best:
                counts += 1
    return dict(canonical=best, stabilizer=counts, orbit=2 * n // counts, group=2 * n)


def compare(native):
    """Сравнивает выдачу при переменном ограничении узлов с длинным запуском."""
    digest = hashlib.sha256()
    cases = [(n, k) for n in range(4, 10) for k in range(3, n) if n * k % 2 == 0]
    cases += [(10, 3), (10, 4), (12, 3), (16, 7), (64, 3), (64, 63)]
    totals = dict(cases=0, packets=0, nodes=0, solutions=0, complete=0)
    for n, k in cases:
        for anchor in (False, True):
            totals["cases"] += 1
            state = b""
            answers = []
            nodes = 0
            bounds = cycle(((1, 1), (3, 2), (11, 3), (37, 5), (137, 7), (541, 17)))
            for _ in range(2048):
                budget, limit = next(bounds)
                options = dict(nodes=budget, anchor=anchor, all=True)
                out = native.exact(n, k, 1, 0, [], n, 60_000, limit, state, options)
                assert 1 <= out["nodes"] <= budget and len(out["solutions"]) <= limit
                assert out["done"] == (not out["state"])
                assert out["done"] or state != out["state"]
                nodes += out["nodes"]
                state = out["state"]
                answers.extend(out["solutions"])
                totals["packets"] += 1
                info = []
                for _, h in out["solutions"]:
                    item = native.symmetry_info(n, 1, h)
                    assert item["canonical"] == h
                    if n <= 12:
                        assert item == group(n, h)
                    info.append(item)
                packet = [n, k, limit, options, dict(out, state=state.hex()), info]
                digest.update((json.dumps(packet, sort_keys=True, separators=(",", ":")) + "\n").encode())
                if out["done"] or nodes >= 8000:
                    break
            else:
                raise RuntimeError("Не достигнут контрольный предел")
            # При прерывании по числу ответов и по числу узлов ядро может
            # сохранить разные позиции внутри одного шага. Сверяем весь поток.
            totals["complete"] += int(out["done"])
            totals["nodes"] += nodes
            totals["solutions"] += len(answers)
            whole = native.exact(
                n, k, 1, 0, [], n, 60_000, 100_000, b"", dict(nodes=nodes, anchor=anchor, all=True)
            )
            assert whole["nodes"] == nodes and whole["solutions"] == answers
            assert whole["done"] == out["done"]
    fingerprint = digest.hexdigest()
    assert fingerprint == REFERENCE, (fingerprint, REFERENCE)
    return dict(totals, sha256=fingerprint)


def main():
    """Проверяет путь к расширению и печатает воспроизводимую сводку."""
    if not __debug__:
        raise RuntimeError("Проверка требует включённых assert")
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--baseline", type=Path)
    args = parser.parse_args()
    root = args.baseline.resolve() if args.baseline else Path(__file__).resolve().parents[1]
    sys.path.insert(0, str(root))
    from engine import _native

    assert Path(_native.__file__).resolve().parent.parent == root
    print(json.dumps(compare(_native), sort_keys=True))


if __name__ == "__main__":
    main()
