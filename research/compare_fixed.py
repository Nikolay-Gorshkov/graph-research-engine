"""Штатный старт R на фиксированном полном двудольном основании.

.venv/bin/python -B research/compare_fixed.py --candidate HEAD --out build/fixed
Для незакоммиченных правок доступен --candidate worktree. Каждый вход —
отдельный реестр, одна точка Grid, первый пакет construct без улучшений.
Эталон и кандидат исполняются в разных процессах из чистых сборок.
Сравниваем качество верхних и нижних оценок, а не время работы.
"""

import argparse
import json
import os
import subprocess
import sys
import tempfile
from pathlib import Path

SCRIPT = Path(__file__).resolve()
if __package__:
    from . import compare_speed as speed
else:
    sys.path.insert(0, str(SCRIPT.parent))
    import compare_speed as speed


PANEL = tuple((m, w, l) for m in (12, 18, 22) for w in (4, 5, 6, 7, 10, 11) for l in (w - 1, w))


def trial(m, w, l, directory):
    """Цикл чередует доли. Список хорд задаёт все остальные пары разных долей."""
    from engine import archive, audit, planner, solver

    n = 2 * m
    case = (n, m, w, l)
    h = {(a, b) for a in range(n) for b in range(a + 1, n) if (a ^ b) & 1 and b - a not in (1, n - 1)}
    fixed = ",".join(f"{a}-{b}" for a, b in sorted(h))
    axes = dict(zip("nkwl", map(str, case), strict=True))
    cfg = planner.validate_config(dict(speed.CFG, stage="cylinder", fixed=fixed, threads=1, **axes))
    with archive.writer(directory) as db:
        with db:
            db.execute("INSERT INTO sessions(id,started,status) VALUES(1,'panel_r','running')")
            grid = planner.Grid(cfg)
            if grid.fill(db, 1, 0, 1) != 1:
                raise ValueError("Точка сетки не зарегистрирована")
            r = archive.task(db, 1)
            if r["kind"] != "R" or not r["ref"] or r["parent"] or tuple(r[x] for x in "nkwl") != case:
                raise ValueError("Изменились параметры фиксированной задачи")
            job = solver.prepare(db, 1, r, cfg, 0)
            out = solver.work(job)
            if job["key"] != "construct" or not out["results"]:
                raise ValueError("Нет результатов стартового пакета")
            solver.commit(db, 1, job, out)
            r = archive.task(db, 1)
        audit.audit(db)
    if min(row[2] for row in out["results"]) != r["ub"] or r["provisional"]:
        raise ValueError("Верхняя граница не подтверждена")
    witnesses = []
    for base, ext, d, _ in out["results"]:
        if {tuple(sorted(e)) for e in base} != h:
            raise ValueError("Фиксированное основание изменено")
        witnesses.append(speed.witness(case, base, ext, 2, d))
    return dict(
        n=n,
        k=m,
        w=w,
        l=l,
        seed=job["seed"],
        lb=r["lb"],
        ub=r["ub"],
        status=speed.status(r["lb"], r["ub"], r["proved"], True),
        method=out["stats"].get("construction", out["method"]),
        witness="+".join(witnesses),
    )


def worker():
    repo = Path.cwd()
    sys.path.insert(0, str(repo))
    from engine import _native, archive, audit, planner, solver

    for mod in (archive, audit, planner, solver, _native):
        if Path(mod.__file__).resolve().parent != repo / "engine":
            raise ValueError("Смешаны сборки")
    identity = json.load(sys.stdin)
    if identity["sources"] != speed.sources(repo) or identity["binary"] != speed.digest(
        Path(_native.__file__).read_bytes()
    ):
        raise ValueError("Сменились исходники или бинарный модуль")
    rows = []
    for params in PANEL:
        with tempfile.TemporaryDirectory() as directory:
            rows.append(trial(*params, directory))
    print(json.dumps(rows))


def compare(base, candidate):
    for (m, w, l), a, b in zip(PANEL, base, candidate, strict=True):
        if (
            any(tuple(row[x] for x in "nkwl") != (2 * m, m, w, l) for row in (a, b))
            or a["seed"] != b["seed"]
        ):
            raise ValueError("Несопоставимые параметры старта")
        if max(a["lb"], b["lb"]) > min(a["ub"], b["ub"]):
            raise ValueError("Несовместимые границы")
    return dict(
        cases=len(PANEL),
        base_proved=sum(r["status"] == "MINIMUM" for r in base),
        candidate_proved=sum(r["status"] == "MINIMUM" for r in candidate),
        smaller_upper=sum(b["ub"] < a["ub"] for a, b in zip(base, candidate, strict=True)),
        larger_lower=sum(b["lb"] > a["lb"] for a, b in zip(base, candidate, strict=True)),
    )


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--out", type=Path, required=True)
    parser.add_argument("--candidate", default="HEAD")
    args = parser.parse_args()
    env = {k: v for k, v in os.environ.items() if not k.startswith("PYTHON")}
    env["PYTHONHASHSEED"] = "0"
    builds, rows = {}, {}
    with tempfile.TemporaryDirectory() as tmp:
        for version, ref in [("base", speed.BASE), ("candidate", args.candidate)]:
            repo = Path(tmp).resolve() / version
            builds[version] = speed.build(repo, ref)
            process = subprocess.run(
                [sys.executable, "-sPB", str(SCRIPT), "--worker"],
                cwd=repo,
                env=env,
                input=json.dumps(builds[version]),
                text=True,
                stdout=subprocess.PIPE,
                check=True,
            )
            rows[version] = json.loads(process.stdout)
    summary = compare(**rows)
    args.out.mkdir(parents=True, exist_ok=True)
    speed.save(args.out / "raw.csv", [dict(version=v, **r) for v in rows for r in rows[v]])
    meta = dict(
        builds=builds,
        summary=summary,
        interpreter=sys.executable,
        python=sys.version,
        solver=speed.CFG,
        driver=speed.digest(SCRIPT.read_bytes()),
        checks=speed.digest(speed.SCRIPT.read_bytes()),
    )
    (args.out / "config.json").write_text(json.dumps(meta, indent=2) + "\n")
    print(json.dumps(summary))


if __name__ == "__main__":
    if sys.argv[1:] == ["--worker"]:
        worker()
    else:
        main()
