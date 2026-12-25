"""Проверка полных каталогов цилиндров по исходным базам run-492 в режиме чтения."""

import collections
import csv
import hashlib
import json
import math
import os
import sqlite3
import struct
import subprocess
import sys
import tempfile
from concurrent.futures import ProcessPoolExecutor, as_completed
from contextlib import closing
from itertools import chain
from pathlib import Path

if not __debug__:
    raise SystemExit("Запустите без -O")
if len(sys.argv) != 3:
    raise SystemExit("Параметры проверки: GRE_PROJECT GRE_STORAGE")
## Каталог программ и результатов проверки.
base = Path(__file__).resolve().parents[1]
## Корень проекта с декодером GRE1.
project = Path(sys.argv[1]).resolve()
## Хранилище исходных реестров.
data = Path(sys.argv[2]).resolve()
sys.path.insert(0, str(project))
from engine.codec import digest, fingerprint, implicit_count, unpack, virtual_at, virtual_rank  # noqa: E402

## Выгрузка проверяемой серии.
camp = data / "campaigns/001-main-8h/results/run-492"


def read(p):
    """Загружает выгрузку CSV с именованными столбцами.

    @param p Путь к исходному CSV.
    """
    with open(p, encoding="utf-8-sig", newline="") as f:
        return list(csv.DictReader(f))


def sha(p):
    """Вычисляет контрольную сумму файла для сверки с исходной серией.

    @param p Путь к проверяемому файлу.
    """
    return hashlib.sha256(Path(p).read_bytes()).hexdigest()


def count(n):
    """Вычисляет число классов по формуле обращения перестановок.

    @param n Число вершин в колесе.
    """
    # Involution count by the number of transpositions.
    f = math.factorial
    involutions = sum(f(n) // (2**j * f(j) * f(n - 2 * j)) for j in range(1 + n // 2))
    return (f(n) + involutions) // 2


def check_one(shard, groups, binary):
    """Сверяет явные и неявные каталоги цилиндров в одной части реестра.

    @param shard Обозначение части реестра.
    @param groups Задачи и основания, сгруппированные по части реестра.
    @param binary Исполняемый файл независимой проверки.
    """
    path = data / "database" / shard / "registry.sqlite"
    assert path.is_file()

    def clean():
        """Проверяет, что рядом с базой нет непустого журнала незавершённой записи."""
        for suffix in ("-wal", "-journal"):
            adj = Path(str(path) + suffix)
            if adj.exists() and adj.stat().st_size:
                raise RuntimeError("Источник занят " + str(path))

    clean()
    out = []
    with closing(sqlite3.connect(path.as_uri() + "?mode=ro&immutable=1", uri=True)) as db:
        db.execute("pragma query_only=ON")
        with subprocess.Popen([binary], stdin=subprocess.PIPE, stdout=subprocess.PIPE, text=False) as proc:
            total = batch = 0
            for q, winners in groups:
                n, k, w, l = map(int, (q[c] for c in "nkwl"))
                assert q["kind"] == "Q" and q["complete"] == "1"
                D = int(q["ub"])
                assert D == int(q["lb"])
                virtual = int(q["implicit"])
                assert all(int(r["implicit"]) == virtual and r["complete"] == "1" for r in winners)
                assert len({r["ref"] for r in winners}) == len(winners) == int(q["parents_won"])
                assert sum(int(r["classes"]) for r in winners) == int(q["classes"])
                coverage = checked = 0
                for r in sorted(winners, key=lambda x: int(x["task"])):
                    assert tuple(int(r[c]) for c in "nkwl") == (n, k, w, l)
                    task, ref, cl, hd = (int(r[x]) for x in ("task", "ref", "classes", "d_parent"))
                    assert D == int(r["ub"]) == int(r["lb"]) and cl > 0
                    assert tuple(
                        db.execute(
                            "SELECT ref,ub,complete,implicit,CAST(classes AS TEXT),parent FROM tasks WHERE id=?",
                            (task,),
                        ).fetchone()
                    ) == (ref, D, 1, virtual, str(cl), int(q["task"]))
                    (hb,) = db.execute("SELECT h FROM wheels WHERE id=?", (ref,)).fetchone()
                    chords = unpack(n, k, 1, 0, hb)
                    assert tuple(sorted(tuple(v) for v in json.loads(r["chords"]))) == chords
                    if virtual:
                        assert w == 2 and (l == 1 or l == n - 1)
                        if l == 1:
                            assert (k == n - 1 and D == 2) or (hd == 2 and n > 2 * k + 1 and D == 3)
                        else:
                            assert D == 2
                        assert cl == count(n) == implicit_count(n)
                        indices = sorted(set([0, cl // 2, cl - 1]))
                        size = len(indices)
                    else:
                        size = cl
                    proc.stdin.write(struct.pack(">6BI", n, k, w, l, D, hd, size))
                    proc.stdin.write(bytes(chain.from_iterable(chords)))

                    def push(ext):
                        """Передаёт внешние рёбра программе независимой проверки."""
                        assert len(ext) == n * w * l // 2
                        proc.stdin.write(bytes(chain.from_iterable(ext)))

                    physical = 0
                    for wh, e, checksum, key in db.execute(
                        "SELECT wheel,e,checksum,key FROM graphs WHERE task=? AND d=? ORDER BY id",
                        (task, D),
                    ):
                        assert wh == ref and digest(n, k, w, l, hb, e) == checksum
                        edges = unpack(n, k, w, l, e)
                        assert fingerprint(n, k, w, l, edges, e) == key
                        if not virtual:
                            push(edges)
                        physical += 1
                    if virtual:
                        assert physical == 1
                        for idx in indices:
                            edges = virtual_at(n, l, idx)
                            assert virtual_rank(n, l, edges) == idx
                            swap = tuple(sorted((b - n, n + a) for a, b in edges))
                            assert virtual_rank(n, l, swap) == idx
                            push(edges)
                    else:
                        assert physical == size
                    coverage += cl
                    batch += 1
                    total += size
                    checked += size
                out.append(
                    dict(
                        N=n,
                        K=k,
                        W=w,
                        L=l,
                        diameter=D,
                        shard=shard,
                        Q=int(q["task"]),
                        representation="implicit" if virtual else "explicit",
                        parents=len(winners),
                        classes=str(coverage),
                        checked=checked,
                        first=0,
                        last=str(coverage - 1),
                    )
                )
            proc.stdin.close()
            got = proc.stdout.read().decode().strip()
            assert proc.wait() == 0 and got == f"{batch} {total}", (shard, got, batch, total)
    clean()
    return out


def main():
    """Проверяет полноту входной выборки и сопоставляет результаты с catalogs.json."""
    sums = {
        "parents.csv": "f0949c5784789cd47f3fe2da0f9ed0ebeab6b59ec1423b91db6a56f7664e39fa",
        "summary.csv": "94137e9ce839079033209fa4856897362e99912dd9afbabb25d989081bd6f144",
    }
    assert all(sha(camp / f) == v for f, v in sums.items())
    qs = {
        (r["shard"], r["task"]): r
        for r in read(camp / "summary.csv")
        if r["kind"] == "Q" and r["complete"] == "1"
    }
    local = {(r["shard"], r["task"]): r for r in read(base / "inputs/Q.csv") if r["GRE_complete"] == "1"}
    assert qs.keys() == local.keys() and len(qs) == 144
    rs = collections.defaultdict(list)
    for r in read(camp / "parents.csv"):
        rs[r["shard"], r["parent"]].append(r)
    groups = collections.defaultdict(list)
    for key, r in qs.items():
        assert r["classes"] == local[key]["classes"] and r["ub"] == local[key]["D2"]
        assert all(r[c] == local[key][c] for c in "nkwl")
        winners = [s for s in rs[key] if s["ub"] == r["ub"]]
        assert all(s["winner"] == "1" for s in winners)
        assert all(int(s["lb"]) > int(r["ub"]) for s in rs[key] if s["ub"] != r["ub"])
        groups[key[0]].append((r, winners))
    output = []
    with tempfile.TemporaryDirectory() as tmp:
        exe = str(Path(tmp) / "validate")
        subprocess.run(
            [os.environ.get("CXX", "c++"), "-O3", "-std=c++17", str(base / "src/catalog.cpp"), "-o", exe],
            check=True,
        )

        def cost(k):
            """Оценивает загрузку по числу явно сохранённых классов."""
            return sum(int(q["classes"]) for q, _ in groups[k] if q["implicit"] == "0")

        with ProcessPoolExecutor(max_workers=3) as pool:
            futures = {
                pool.submit(check_one, s, groups[s], exe): s for s in sorted(groups, key=cost, reverse=True)
            }
            for future in as_completed(futures):
                rec = future.result()
                print(
                    futures[future], len(rec), sum(r["checked"] for r in rec), file=sys.stderr, flush=True
                )
                output.extend(rec)
    output.sort(key=lambda r: tuple(r[v] for v in "NKWL"))
    totals = {}
    for mode in ("explicit", "implicit"):
        yy = [x for x in output if x["representation"] == mode]
        totals[mode] = dict(
            catalogues=len(yy),
            local_rows=sum(x["parents"] for x in yy),
            checked=sum(x["checked"] for x in yy),
            classes=str(sum(int(x["classes"]) for x in yy)),
        )
    assert totals["explicit"]["classes"] == str(totals["explicit"]["checked"])
    report = dict(
        data_sha256=sums, decoding_sha256=sha(project / "engine/codec.py"), totals=totals, rows=output
    )
    archive = base / "results/catalogs.json"
    if archive.exists():
        assert json.loads(archive.read_text()) == report
    print(json.dumps(report, ensure_ascii=False, indent=2))


if __name__ == "__main__":
    main()
