"""Проверка всех сохранённых колёс в 51 полном каталоге серии run-492."""

import json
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

from catalogs import base, camp, data, digest, fingerprint, project, read, sha, unpack


def verify(r, binary):
    """Проверяет рёбра и контрольные суммы всех представителей одного полного каталога колёс.

    @param r Строка таблицы параметров.
    @param binary Исполняемый файл независимой проверки.
    """
    n, k, d, m, task = [int(r[c]) for c in ("n", "k", "ub", "classes", "task")]
    path = data / "database" / r["shard"] / "registry.sqlite"
    assert path.is_file() and int(r["lb"]) == d
    for suffix in ("-wal", "-journal"):
        p = Path(str(path) + suffix)
        if p.exists() and p.stat().st_size:
            raise RuntimeError("Источник занят " + str(path))
    with closing(sqlite3.connect(path.as_uri() + "?mode=ro&immutable=1", uri=True)) as db:
        db.execute("pragma query_only=ON")
        assert db.execute(
            "SELECT n,k,ub,complete,implicit,CAST(classes AS TEXT) FROM tasks WHERE id=?", (task,)
        ).fetchone() == (n, k, d, 1, 0, str(m))
        with subprocess.Popen([binary], stdin=subprocess.PIPE, stdout=subprocess.PIPE) as proc:
            proc.stdin.write(struct.pack(">6BI", n, k, 1, 0, d, d, m))
            count = 0
            query = "SELECT h.h,h.d,h.checksum,h.key,g.e,g.checksum,h.n,h.k FROM graphs g JOIN wheels h ON h.id=g.wheel WHERE g.task=? AND g.d=? ORDER BY g.id"
            for hb, hd, c1, key, e, c2, hn, hk in db.execute(query, (task, d)):
                assert (hn, hk, hd) == (n, k, d) and not e and c1 == c2 == digest(n, k, 1, 0, hb, b"")
                edges = unpack(n, k, 1, 0, hb)
                assert len(edges) * 2 == n * (k - 2) and key == fingerprint(n, k, 1, 0, edges, hb)
                proc.stdin.write(bytes(chain.from_iterable(edges)))
                count += 1
            proc.stdin.close()
            got = proc.stdout.read().decode().strip()
            assert proc.wait() == 0 and got == f"1 {m}" and count == m
    return dict(
        N=n,
        K=k,
        diameter=d,
        shard=r["shard"],
        P=task,
        representation="explicit",
        classes=str(m),
        checked=count,
        first=0,
        last=str(m - 1),
    )


def wheel_audit():
    """Сверяет 51 полный каталог с выгрузкой и отчётом wheel_catalogs.json."""
    sums = {"summary.csv": "94137e9ce839079033209fa4856897362e99912dd9afbabb25d989081bd6f144"}
    assert all(sha(camp / f) == v for f, v in sums.items())
    pp = [r for r in read(camp / "summary.csv") if r["kind"] == "P" and r["complete"] == "1"]
    local = {
        (r["shard"], r["task"]): r
        for r in read(base / "inputs/atlas.csv")
        if r["kind"] == "P" and r["GRE_complete"] == "1"
    }
    assert len(pp) == len(local) == 51
    for r in pp:
        item = local[r["shard"], r["task"]]
        assert (r["classes"], r["ub"]) == (item["GRE_full_count"], item["D"])
    output = []
    with tempfile.TemporaryDirectory() as tmp:
        exe = str(Path(tmp) / "validate")
        subprocess.run(
            [os.environ.get("CXX", "c++"), "-O3", "-std=c++17", str(base / "src/catalog.cpp"), "-o", exe],
            check=True,
        )
        with ProcessPoolExecutor(max_workers=3) as pool:
            futures = [pool.submit(verify, r, exe) for r in sorted(pp, key=lambda r: -int(r["classes"]))]
            for future in as_completed(futures):
                rec = future.result()
                print(rec["shard"], rec["checked"], file=sys.stderr, flush=True)
                output.append(rec)
    output.sort(key=lambda r: (r["N"], r["K"]))
    report = dict(
        data_sha256=sums,
        decoding_sha256=sha(project / "engine/codec.py"),
        totals=dict(catalogues=len(output), checked=sum(x["checked"] for x in output)),
        rows=output,
    )
    archive = base / "results/wheel_catalogs.json"
    if archive.exists():
        assert json.loads(archive.read_text()) == report
    print(json.dumps(report, ensure_ascii=False, indent=2))


if __name__ == "__main__":
    wheel_audit()
