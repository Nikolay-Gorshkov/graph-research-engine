"""Сверка всех опубликованных графов с независимым проверяющим модулем."""

import csv
import gzip
import hashlib
import json
import sys
import tempfile
from collections import Counter
from pathlib import Path

## Каталог с исходными графами и независимым проверяющим модулем.
base = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(base))


def series():
    """Перечисляет свидетельства P, Q, R и примеры на шести и семи слоях с гистограммами расстояний."""
    data = base / "inputs"
    for s in (data / "witness357.jsonl").read_text().splitlines():
        z = json.loads(s)
        yield (
            ("P" if z["w"] == 1 else "Q"),
            z,
            list(dict(sorted(z["pairs"].items(), key=lambda x: int(x[0]))).values()),
        )
    with gzip.open(data / "R_edges.jsonl.gz", "rt") as f:
        for s in f:
            z = json.loads(s)
            yield "R", z, z["distances"]
    for z in json.loads((data / "seven.json").read_text())["examples"]:
        yield "W6-7", z, z["distances"]


def main():
    """Восстанавливает графы, запускает независимую проверку и побайтно сравнивает итоговый CSV."""
    from qa.graphqa.validate import audit

    if not __debug__:
        raise SystemExit("Запустите без -O")
    records = []
    with tempfile.TemporaryDirectory() as tmp:
        path = Path(tmp) / "graph.json"
        for i, (tag, z, hist) in enumerate(series()):
            n, k, w, l = (z[t] for t in "nkwl")
            f = z["F1"] if "F1" in z else z["chords"]
            outer = z["F2"] if "F2" in z else z["external"]
            parent = [[a, (a + 1) % n] for a in range(n)] + f
            edges = [[a * n + x, a * n + y] for a in range(w) for x, y in parent] + outer
            d = z["D"]
            assert d == len(hist)
            graph = dict(
                N=n,
                K=k,
                edges=edges,
                diameter=d,
                score=[d, hist[-1], sum((j + 1) * v for j, v in enumerate(hist))],
            )
            if w > 1:
                graph.update(W=w, L=l, parent_edges=parent)
            path.write_text(json.dumps(graph, sort_keys=True))
            result = audit(path)
            assert result["result"] and not result["issues"], (i, tag, n, k, w, l, result)
            assert w == 1 or result["parent_checked"]
            checked = result["result"]
            assert (
                checked["score"] == graph["score"]
                and checked["order"] == n * w
                and checked["degree"] == k + l
            )
            records.append(
                dict(
                    row=i + 1,
                    source=tag,
                    n=n,
                    k=k,
                    w=w,
                    l=l,
                    D=d,
                    last=hist[-1],
                    total=graph["score"][2],
                    input_sha256=result["sha256"],
                    wheel_id=z.get("wheel_id", z.get("H", "")),
                )
            )
    count = Counter(r["source"] for r in records)
    assert count == {"P": 113, "Q": 244, "R": 5551, "W6-7": 4}
    dest = base / "results/graphqa.csv"
    with tempfile.TemporaryDirectory() as tmp:
        out = Path(tmp) / "graphqa.csv"
        with out.open("w", encoding="utf-8-sig", newline="") as f:
            tab = csv.DictWriter(f, fieldnames=records[0].keys())
            tab.writeheader()
            tab.writerows(records)
        if not dest.exists() and "--build" in sys.argv:
            dest.write_bytes(out.read_bytes())
        assert out.read_bytes() == dest.read_bytes()
    print("Проверено записей", len(records), dict(count))
    print(
        "Проверены рёбра, копии исходного колеса, диаметр, число наиболее удалённых пар и сумма расстояний."
    )
    print("Файл с записями", hashlib.sha256(dest.read_bytes()).hexdigest())
    print("Число записей не является числом разных задач. Нижние границы проверяются отдельно.")


if __name__ == "__main__":
    main()
