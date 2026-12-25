"""Извлечение представителя из проверенного каталога без записи в реестр."""

import hashlib
import json
import sqlite3
import sys
from contextlib import closing
from pathlib import Path


def hashfile(p):
    """Возвращает контрольную сумму файла в шестнадцатеричном виде.

    @param p Путь к проверяемому файлу.
    """
    return hashlib.sha256(p.read_bytes()).hexdigest()


def select(catalog, storage, key, par, idx):
    """Читает класс из неизменяемого снимка и сверяет параметры, номер и диаметр.

    @param catalog Записи проверенных каталогов.
    @param storage Корень хранилища исходных расчётов.
    @param key Тип каталога P или Q.
    @param par Параметры запрошенной задачи.
    @param idx Номер представителя с нуля.
    """
    from engine.archive import graph

    row = catalog.get((key, par))
    if row is None:
        raise SystemExit("Этих параметров нет в списке полных каталогов")
    if not 0 <= idx < int(row["classes"]):
        raise SystemExit("Диапазон номеров от 0 до " + row["last"])
    path = storage / "database" / row["shard"] / "registry.sqlite"
    assert path.is_file()
    for suffix in ("-wal", "-journal"):
        p = Path(str(path) + suffix)
        if p.exists() and p.stat().st_size:
            raise RuntimeError("Источник занят " + str(path))
    with closing(sqlite3.connect(path.resolve().as_uri() + "?mode=ro&immutable=1", uri=True)) as db:
        db.row_factory = sqlite3.Row
        db.execute("pragma query_only=ON")
        item = graph(db, row[key], idx)
    assert tuple(item[c] for c in ("nk" if key == "P" else "nkwl")) == par
    assert int(item["count"]) == int(row["classes"]) and int(item["index"]) == idx
    assert item["diameter"] == row["diameter"]
    return item


def main():
    """Выгружает выбранный граф или проверяет крайние и средние позиции каждого полного каталога."""
    if not __debug__:
        raise SystemExit("Запустите без -O")
    if len(sys.argv) < 4:
        raise SystemExit("representative.py GRE_PROJECT GRE_STORAGE {P N K i | Q N K W L i | --check}")
    root = Path(__file__).resolve().parents[1]
    project, storage = map(lambda x: Path(x).resolve(), sys.argv[1:3])
    sys.path.insert(0, str(project))

    catalog = {}
    for key, f in [("P", "wheel_catalogs"), ("Q", "catalogs")]:
        record = json.loads((root / "results" / (f + ".json")).read_text())
        assert hashfile(project / "engine/codec.py") == record["decoding_sha256"]
        for name, expected in record["data_sha256"].items():
            assert hashfile(storage / "campaigns/001-main-8h/results/run-492" / name) == expected
        for r in record["rows"]:
            par = tuple(r[t] for t in ("NK" if key == "P" else "NKWL"))
            assert (key, par) not in catalog
            catalog[key, par] = r

    if sys.argv[3:] == ["--check"]:
        controls = 0
        for k, par in catalog:
            size = int(catalog[k, par]["classes"])
            indices = set((0, size // 2, size - 1))
            assert len(set(select(catalog, storage, k, par, i)["class_key"] for i in indices)) == len(
                indices
            )
            controls += len(indices)
        print(
            json.dumps(
                dict(
                    catalogues=len(catalog),
                    tests=controls,
                    indices="0, floor(count/2), count-1, distinct only",
                )
            )
        )
    else:
        value = select(catalog, storage, sys.argv[3], tuple(map(int, sys.argv[4:-1])), int(sys.argv[-1]))
        print(json.dumps(value, ensure_ascii=False, indent=2))


if __name__ == "__main__":
    main()
