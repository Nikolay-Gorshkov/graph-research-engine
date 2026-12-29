"""Проверка качества старта Q и прямой конструкции на двух панелях.

.venv/bin/python -B research/compare_sparse.py --candidate HEAD --out build/sparse
Для незакоммиченных изменений доступен --candidate worktree. Входы первой
панели — все 56 строк 2≤L<W−1 из выборки e253858. Для каждой из 31 открытых
строк меняем ровно одну координату на ±1 или ±2, оставляя допустимые
параметры, N≤64 и W≤12. Убираем повторы внутри второй панели. Панели могут
пересекаться, их показатели нельзя складывать. Отжиг не запускается.
"""

import argparse
import csv
import io
import json
import os
import statistics
import subprocess
import sys
import tempfile
from contextlib import redirect_stdout
from pathlib import Path
from time import perf_counter_ns

SCRIPT = Path(__file__).resolve()
BASE = "8471722a78a1f486447e2120170efe10a2db67b0"
SOURCE = "research/results/e253858/next/pairs.csv"
if __package__:
    from . import compare_speed as protocol
else:
    sys.path.insert(0, str(SCRIPT.parent))
    import compare_speed as protocol


def panels():
    rows = subprocess.check_output(["git", "show", f"{BASE}:{SOURCE}"], cwd=SCRIPT.parent.parent)
    initial, neighbors = [], set()
    for row in csv.DictReader(io.StringIO(rows.decode())):
        if row["version"] != "candidate" or not 2 <= int(row["l"]) < int(row["w"]) - 1:
            continue
        case = tuple(int(row[x]) for x in "nkwl")
        initial.append(case)
        if int(row["proved"]):
            continue
        for axis in range(4):
            for delta in (-2, -1, 1, 2):
                moved = list(case)
                moved[axis] += delta
                n, k, w, l = moved
                if (
                    4 <= n <= 64
                    and 3 <= k < n
                    and 2 <= l < w - 1
                    and w <= 12
                    and n * k % 2 == n * w * l % 2 == 0
                ):
                    neighbors.add(tuple(moved))
    if len(initial) != len(set(initial)) or (len(initial), len(neighbors)) != (56, 313):
        raise ValueError("Изменился состав выборки")
    return {"initial": initial, "neighbors": sorted(neighbors)}, protocol.digest(rows)


def miss(case, rounds, solver, sparse_layers):
    """Медианы времени до UNKNOWN с очисткой кешей орбит и при повторном вызове."""
    result = {}
    for mode in ("cold", "warm"):
        sample = []
        for _ in range(rounds):
            if mode == "cold":
                for name in ("_base", "_cyclic"):
                    cached = getattr(sparse_layers, name, None)
                    if hasattr(cached, "cache_clear"):
                        cached.cache_clear()
            start = perf_counter_ns()
            answer = solver.construct(*case, include_edges=True)
            sample.append(perf_counter_ns() - start)
            if answer["status"] != "unknown":
                raise ValueError("Изменился статус при повторном вызове")
        result[mode + "_ns"] = statistics.median(sample)
    return result


def worker():
    repo = Path.cwd()
    sys.path.insert(0, str(repo))
    from engine import _native, archive, audit, planner, solver, sparse_layers

    args = json.load(sys.stdin)
    identity = args["identity"]
    for module in (archive, audit, planner, solver, sparse_layers, _native):
        if Path(module.__file__).resolve().parent != repo / "engine":
            raise ValueError("Смешаны сборки")
    if identity["sources"] != protocol.sources(repo) or identity["binary"] != protocol.digest(
        Path(_native.__file__).read_bytes()
    ):
        raise ValueError("Нарушена идентичность сборки")
    rows = []
    for panel, cases in args["panels"].items():
        for case in cases:
            case = tuple(case)
            planner.validate_config(
                dict(protocol.CFG, stage="both", **dict(zip("nkwl", map(str, case), strict=True)))
            )
            with tempfile.TemporaryDirectory() as tmp, redirect_stdout(io.StringIO()):
                direct = protocol.direct(case, solver)
                start = protocol.start(case, solver, archive, audit, tmp)
            row = dict(panel=panel, **dict(zip("nkwl", case, strict=True)))
            row.update({field: value for field, value in start.items() if not field.endswith("ns")})
            row.update(
                {"direct_" + field: value for field, value in direct.items() if not field.endswith("ns")}
            )
            if panel == "initial" and direct["status"] == "UNKNOWN":
                row.update(miss(case, args["rounds"], solver, sparse_layers))
            rows.append(row)
    print(json.dumps(rows))


def compare(base, candidate):
    summary = {}
    for a, b in zip(base, candidate, strict=True):
        if any(a[k] != b[k] for k in ("panel", "n", "k", "w", "l", "p_seed", "q_seed")):
            raise ValueError("Изменились входы или начальные значения")
        if (
            a["cap_proved"]
            and b["cap_proved"]
            and (a["cap"] != b["cap"] or max(a["lb"], b["lb"]) > min(a["ub"], b["ub"]))
        ):
            raise ValueError("Несовместимые доказанные границы")
        totals = summary.setdefault(
            a["panel"],
            dict(
                points=0,
                base_proved=0,
                candidate_proved=0,
                improved=0,
                worse=0,
                lost_proofs=0,
                direct_new=0,
                direct_worse=0,
            ),
        )
        totals["points"] += 1
        totals["base_proved"] += a["status"] == "MINIMUM"
        totals["candidate_proved"] += b["status"] == "MINIMUM"
        totals["improved"] += b["ub"] < a["ub"]
        totals["worse"] += b["ub"] > a["ub"]
        totals["lost_proofs"] += a["status"] == "MINIMUM" and b["status"] != "MINIMUM"
        totals["direct_new"] += a["direct_status"] == "UNKNOWN" and b["direct_status"] != "UNKNOWN"
        totals["direct_worse"] += a["direct_status"] != "UNKNOWN" and (
            b["direct_status"] == "UNKNOWN" or b["direct_ub"] > a["direct_ub"]
        )
    return summary


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--candidate", default="HEAD")
    parser.add_argument("--out", type=Path, required=True)
    parser.add_argument("--miss-rounds", type=int, default=25)
    args = parser.parse_args()
    if args.miss_rounds < 1:
        parser.error("Нужны положительные числа повторов")
    cases, source = panels()
    env = {k: v for k, v in os.environ.items() if not k.startswith("PYTHON")}
    env["PYTHONHASHSEED"] = "0"
    builds, rows = {}, {}
    with tempfile.TemporaryDirectory() as tmp:
        for version, ref in (("base", BASE), ("candidate", args.candidate)):
            repo = Path(tmp).resolve() / version
            builds[version] = protocol.build(repo, ref)
            options = dict(identity=builds[version], panels=cases, rounds=args.miss_rounds)
            output = subprocess.check_output(
                [sys.executable, "-sPB", str(SCRIPT), "--worker"],
                cwd=repo,
                env=env,
                input=json.dumps(options),
                text=True,
            )
            rows[version] = json.loads(output)
    summary = compare(**rows)
    meta = dict(
        builds=builds,
        summary=summary,
        python=sys.version,
        interpreter=sys.executable,
        solver=protocol.CFG,
        source=source,
        rounds=args.miss_rounds,
        overlap=len(set(cases["initial"]) & set(cases["neighbors"])),
        driver=protocol.digest(SCRIPT.read_bytes()),
        checks=protocol.digest(protocol.SCRIPT.read_bytes()),
    )
    args.out.mkdir(parents=True, exist_ok=True)
    protocol.save(args.out / "raw.csv", [dict(version=v, **row) for v in rows for row in rows[v]])
    (args.out / "config.json").write_text(json.dumps(meta, indent=2) + "\n")
    print(json.dumps(summary))


if __name__ == "__main__":
    if sys.argv[1:] == ["--worker"]:
        worker()
    else:
        main()
