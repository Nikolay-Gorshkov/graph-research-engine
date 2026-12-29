"""Два коммита GRE на фиксированных входах Q. Запуск из корня GRE-research.

.venv/bin/python -B research/compare_next.py --base 8830210 --candidate HEAD --out build/next
Для незакоммиченных изменений укажите --candidate worktree. Ключ --plan только выводит
набор входов. Режим --suite legacy повторяет старые 256, --suite next даёт 320 новых.
Таблицы, бюджет и стартовый пакет взяты из 8830210 для обеих сборок.
Если доказаны все текущие R, а Q ещё открыт, отжиг на них невозможен.
Такой вход сохраняется как нерешённый, с нулём шагов и closed_parents=1.

Новая выборка исключает все четвёрки N,K,W,L из CSV research на момент 8830210.
Пять целевых серий по 64 входа. Итоги описывают эти серии при фиксированном seed,
без экстраполяции на произвольные графы. Шаги отжига не измеряют время построения.
"""

import argparse
import csv
import hashlib
import json
import platform
import shutil
import subprocess
import sys
import tempfile
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
FROZEN = "88302109d3587f747b4c36a63ce5c970946b77c0"
ORIGINAL = "e8807e4f0a169b48febe80bc7c8c80a197b9c954"
# Совпадение двух независимых сборок 8830210 на всех 320 новых входах (поля LEGACY).
FROZEN_RESULTS = "e50c506a31954e371c5b2dc2b8ae660e57c773b34895ef8497fd93454d24aa34"
GROUPS = ("matching", "three", "boundary", "other", "two")
KEYS = ("family", "n", "k", "w", "l")
LEGACY = ("n", "k", "w", "l", "proved", "final_proved", "steps", "final_ub", "lb", "provisional")
FIELDS = (*KEYS, "seed", "cap", *LEGACY[4:], "ub", "rules", "h_sha256", "e_sha256", "closed_parents")


def sha(data):
    return hashlib.sha256(data).hexdigest()


def old_cases(research):
    """Объединяет таблицы архива, включая проверки, контрольные задачи и старую выборку."""
    seen = set()
    for path in sorted(research.rglob("*.csv")):
        with path.open(encoding="utf-8-sig") as src:
            reader = csv.DictReader(src)
            labels = {field.lower(): field for field in reader.fieldnames}
            if set("nkwl") <= labels.keys():
                for row in reader:
                    if row[labels["w"]]:
                        seen.add(tuple(int(row[labels[x]]) for x in "nkwl"))
    return seen


def holdout(seen):
    """Отбор независимо от результатов. В пятой серии половина мест у K−⌊N/2⌋≤2."""
    pools = {name: [] for name in (*GROUPS, "near")}
    for n in range(33, 97):
        for k in range(3, n - 1):
            if n * k % 2:
                continue
            if k >= n // 2 and (n, k, 2, 1) not in seen:
                pools["near" if k - n // 2 <= 2 else "two"].append((n, k, 2, 1))
            if n > 64:
                continue
            for w in range(3, min(12, 512 // n) + 1):
                for l in range(1, 2 * w + 1):
                    if n * w * l % 2 or (n, k, w, l) in seen:
                        continue
                    if l == 1:
                        group = "matching"
                    elif (w, l) == (3, 2):
                        if abs(n - 2 * k) > 5:
                            continue
                        group = "three"
                    elif w >= 4 and l == w - 1 and n == 2 * k + w - 1:
                        group = "boundary"
                    else:
                        group = "other"
                    pools[group].append((n, k, w, l))
    for group, pool in pools.items():
        limit = 32 if group in ("near", "two") else 64
        if len(pool) < limit:
            raise ValueError(f"Мало входов для серии {group}")
        for case in sorted(pool, key=lambda x: sha(f"GRE-next-v1/{x}".encode()))[:limit]:
            yield ("two" if group == "near" else group, *case)


def legacy(research):
    """Читает полный прежний результат отдельно для обоих контрольных коммитов."""
    raw = (research / "results/benchmark_sample.csv").read_bytes()
    if sha(raw) != "4f2e502fff4f30096e7190d3286c4899ec9cfd10fe3e533cda5e086dacb660c8":
        raise ValueError("Изменился исходный опыт на 256 входах")
    tables = {ORIGINAL: [], FROZEN: []}
    for row in csv.DictReader(raw.decode().splitlines()):
        tables[{"base": ORIGINAL, "branch": FROZEN}[row["version"]]].append(
            tuple(int(row[x]) for x in LEGACY)
        )
    return tables


def plan(research, suite):
    new = list(holdout(old_cases(research)))
    if sha(json.dumps(new).encode()) != "cd928e31dbdb5ab3da060571d0d71ed84e0c9d3e865e6e3f9519e9737676d3e0":
        raise ValueError("Изменился план на 320 входах")
    old = [("legacy", *row[:4]) for row in legacy(research)[FROZEN]]
    if len({case[1:] for case in old + new}) != 576:
        raise ValueError("Повторные входы")
    if suite == "all":
        return old + new
    if suite == "next":
        return new
    return [case for case in old + new if case[0] == suite]


def measure(db, protocol, family, n, k, w, l):
    """Два старта и максимум один пакет отжига, включая отказ от уже решённой R."""
    from engine import archive, audit, solver

    cfg = dict(
        engine="anneal", strategy="proof", batch=64, seed=protocol.SEED, steps=protocol.STEPS, joint=False
    )
    with db:
        db.execute("INSERT INTO sessions(id,started,status) VALUES(1,'benchmark','running')")
        _, _, parent = protocol.packet(db, archive.ensure(db, 1, n, k), cfg)
        q = archive.ensure(db, 1, n, k, w, l, parent=parent["id"])
        job, out, first = protocol.packet(db, q, cfg)
    if job["key"] != "construct" or first["complete"]:
        raise ValueError("Изменился стартовый пакет")
    final, steps, closed = first, 0, 0
    if not first["proved"]:
        with db:
            trial = solver.prepare(db, 1, dict(first), cfg, 0)
            if trial is None:
                children = db.execute(
                    "SELECT r.proved FROM tasks r JOIN wheels h ON h.id=r.ref "
                    "WHERE r.parent=? AND h.d=(SELECT ub FROM tasks WHERE id=?)",
                    (q["id"], parent["id"]),
                ).fetchall()
                if not children or not all(row[0] for row in children):
                    raise ValueError("Нет задания при открытой R")
                closed = 1
            else:
                if trial["key"] != "search-anneal" or trial["state"] or trial["seed"] != job["seed"] + 31:
                    raise ValueError("Изменились метод или начальное состояние отжига")
                extra = solver.work(trial)
                solver.commit(db, 1, trial, extra)
                steps = extra["stats"]["steps"]
                if not 0 <= steps <= protocol.STEPS:
                    raise ValueError("Превышен бюджет отжига")
            final = archive.task(db, q["id"])
    audit.audit(db)
    # Совместное построение Q иногда одновременно улучшает P.
    # Сравниваем действующие пределы после публикации обоих стартов.
    parent = archive.task(db, parent["id"])
    chords, external, _, _ = out["results"][0]
    return dict(
        family=family,
        n=n,
        k=k,
        w=w,
        l=l,
        seed=job["seed"],
        cap=parent["ub"],
        lb=first["lb"],
        ub=first["ub"],
        proved=first["proved"],
        provisional=first["provisional"],
        steps=steps,
        final_proved=final["proved"],
        final_ub=final["ub"],
        closed_parents=closed,
        rules="+".join(s["id"] for s in json.loads(first["cert"]) if s["lb"] == first["lb"]),
        h_sha256=sha(json.dumps(chords).encode()),
        e_sha256=sha(json.dumps(external).encode()),
    )


def worker(research):
    """Отдельный интерпретатор с неизменным кодом опыта для измерения одной сборки."""
    repo = Path.cwd()
    sys.path[:0] = [str(research), str(repo)]
    import benchmark_layers
    from engine import _native, archive, audit, solver

    if Path(benchmark_layers.__file__).resolve().parent != research:
        raise ValueError("Подменён протокол")
    for module in (archive, audit, solver, _native):
        if Path(module.__file__).resolve().parent != repo / "engine":
            raise ValueError("Подменена сборка")
    sources = sorted((*repo.glob("cpp/*.cpp"), *repo.glob("cpp/*.hpp")))
    digest = hashlib.sha256()
    for path in sources + sorted(repo.glob("engine/*.py")):
        digest.update(path.name.encode() + b"\0" + path.read_bytes())
    rows = []
    for case in json.load(sys.stdin):
        with tempfile.TemporaryDirectory() as tmp, archive.writer(tmp) as db:
            result = measure(db, benchmark_layers, *case)
            rows.append({x: result[x] for x in FIELDS})
    native = sha(Path(_native.__file__).read_bytes())
    print(json.dumps(dict(sources=digest.hexdigest(), native=native, rows=rows)))


def unpack(repo, commit, *paths):
    data = subprocess.check_output(["git", "archive", commit, *paths], cwd=ROOT)
    subprocess.run(["tar", "-xf", "-"], cwd=repo, input=data, check=True)


def snapshot(repo, ref):
    """В снимок рабочего дерева не попадают .so, кэши Python и каталог CMake."""
    repo.mkdir()
    if ref == "worktree":
        shutil.copy(ROOT / "CMakeLists.txt", repo)
        for folder in ("cpp", "engine"):
            shutil.copytree(
                ROOT / folder,
                repo / folder,
                ignore=shutil.ignore_patterns("*.so", "*.pyd", "__pycache__"),
            )
        return ref
    commit = subprocess.check_output(
        ["git", "rev-parse", "--verify", "--end-of-options", ref + "^{commit}"], cwd=ROOT, text=True
    ).strip()
    unpack(repo, commit)
    return commit


def run(repo, commit, research, cases):
    (repo / ".venv").symlink_to(sys.prefix, target_is_directory=True)
    for command in [
        ["cmake", "-S", ".", "-B", "build", "-DCMAKE_BUILD_TYPE=Release"],
        ["cmake", "--build", "build", "--parallel", "2"],
    ]:
        subprocess.run(command, cwd=repo, check=True, stdout=sys.stderr)
    command = [sys.executable, "-IB", str(Path(__file__).resolve()), "--worker", str(research)]
    data = json.loads(subprocess.check_output(command, cwd=repo, input=json.dumps(cases).encode()))
    rows = data.pop("rows")
    data["revision"] = commit
    if [tuple(row[k] for k in KEYS) for row in rows] != cases:
        raise ValueError("Нарушен состав или порядок выборки")
    if commit in (FROZEN, ORIGINAL):
        builds = json.loads((research / "results/benchmark_layers.json").read_bytes())["builds"]
        if data["sources"] != builds["branch" if commit == FROZEN else "base"]["sources"]:
            raise ValueError("Изменились исходники контрольной версии")
        old = [tuple(row[k] for k in LEGACY) for row in rows if row["family"] == "legacy"]
        if old and old != legacy(research)[commit]:
            raise ValueError("Старое сравнение на 256 входах не воспроизведено")
        new = [tuple(row[k] for k in LEGACY) for row in rows if row["family"] != "legacy"]
        if commit == FROZEN and len(new) == 320 and sha(json.dumps(new).encode()) != FROZEN_RESULTS:
            raise ValueError("Не воспроизведён эталон 8830210 на 320 входах")
    return data, rows


def compare(left, right):
    """Считает парные изменения и отделяет условные результаты при недоказанном P."""
    for a, b in zip(left, right, strict=True):
        if any(a[k] != b[k] for k in (*KEYS, "seed")):
            raise ValueError("Нарушены условия сравнения")
        if not (a["provisional"] or b["provisional"]):
            if a["cap"] != b["cap"] or max(a["lb"], b["lb"]) > min(a["final_ub"], b["final_ub"]):
                raise ValueError(f"Несовместимые доказательства на {tuple(a[k] for k in KEYS)}")
    totals = {}
    for group in dict.fromkeys(row["family"] for row in left):
        pairs = [(a, b) for a, b in zip(left, right, strict=True) if a["family"] == group]
        stats = {"n": len(pairs)}
        for key in ("proved", "final_proved", "steps", "provisional"):
            stats[key] = [sum(pair[i][key] for pair in pairs) for i in [0, 1]]
        for key in ("proved", "final_proved"):
            stats[key + "_gained"] = sum(a[key] < b[key] for a, b in pairs)
            stats[key + "_lost"] = sum(a[key] > b[key] for a, b in pairs)
        totals[group] = stats
    return totals


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--base", default=FROZEN)
    parser.add_argument("--candidate", default="HEAD")
    parser.add_argument("--suite", choices=["all", "legacy", "next", *GROUPS], default="all")
    parser.add_argument("--out", type=Path)
    parser.add_argument("--plan", action="store_true")
    parser.add_argument("--worker", type=Path, help=argparse.SUPPRESS)
    args = parser.parse_args()
    if args.worker:
        return worker(args.worker)
    if not args.plan and not args.out:
        parser.error("Укажите --out DIR для сохранения результата")
    with tempfile.TemporaryDirectory() as tmp:
        folder = Path(tmp).resolve()
        unpack(folder, FROZEN, "research")
        research = folder / "research"
        cases = plan(research, args.suite)
        if args.plan:
            print(json.dumps(cases))
            return
        versions = {name: snapshot(folder / name, getattr(args, name)) for name in ("base", "candidate")}
        builds, rows = {}, {}
        for name, commit in versions.items():
            builds[name], rows[name] = run(folder / name, commit, research, cases)
        if (
            builds["base"]["sources"] == builds["candidate"]["sources"]
            and rows["base"] != rows["candidate"]
        ):
            raise ValueError("Разные результаты двух сборок с одинаковыми исходниками")
        summary = compare(rows["base"], rows["candidate"])
        args.out.mkdir(parents=True, exist_ok=True)
        table = args.out / "pairs.csv"
        with table.open("w", newline="") as out:
            writer = csv.DictWriter(out, ("version", *FIELDS), lineterminator="\n")
            writer.writeheader()
            for name in rows:
                writer.writerows(dict(version=name, **row) for row in rows[name])
        meta = dict(
            protocol=FROZEN,
            script=sha(Path(__file__).read_bytes()),
            suite=args.suite,
            plan=sha(json.dumps(cases).encode()),
            csv=sha(table.read_bytes()),
            python=sys.version,
            platform=platform.platform(),
            builds=builds,
            summary=summary,
        )
        (args.out / "comparison.json").write_text(json.dumps(meta, indent=2) + "\n")
        print(json.dumps(summary, indent=2))


if __name__ == "__main__":
    main()
