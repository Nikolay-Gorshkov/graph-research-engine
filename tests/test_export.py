"""Обмен со сторонним декодером и проверка структуры независимо от SHA-256."""

import csv
import hashlib
import io
import json
from itertools import combinations

import networkx as nx
import pyarrow.parquet as pq
import pytest

from engine import archive, export
from engine.codec import all_edges, pairs, ring
from engine.verify import check

## Запись колеса с треугольниками.
WHEEL = dict(n=6, k=3, w=1, l=0, diameter=2, chords=((0, 2), (1, 4), (3, 5)), external=())
## Запись двухслойного графа с большим номером класса.
CYLINDER = dict(
    WHEEL,
    w=2,
    l=1,
    external=((0, 6), (1, 7), (2, 9), (3, 8), (4, 11), (5, 10)),
    parent_id=2,
    index="197000000000000000003",
    count="197000000000000000004",
)
## Проверяемые форматы экспорта одного представителя.
FORMATS = ["json", "graph6", "sparse6"]


@pytest.mark.parametrize("fmt", FORMATS)
@pytest.mark.parametrize("record", [WHEEL, CYLINDER])
def test_export_read(record, fmt):
    """Восстанавливает граф из каждого поддерживаемого формата.

    @param record Данные одного представителя.
    @param fmt Формат обмена данными.
    """
    data = export.encode(record, fmt)
    result = export.read(data, fmt)
    for key, value in record.items():
        assert value == result[key]
    assert result["stats"]["diameter"] == 2
    assert export.encode(result, fmt) == data
    if fmt == "json":
        assert json.loads(data)["schema"] == "GRE/1"
    else:
        first, meta = data.splitlines()
        assert b"chords" not in meta and b"external" not in meta
        graph = (nx.from_graph6_bytes if fmt == "graph6" else nx.from_sparse6_bytes)(first)
        assert pairs(graph.edges()) == result["edges"]


@pytest.mark.parametrize("fmt", FORMATS)
def test_large_header_and_distributions(fmt):
    """Проверяет расширенный заголовок и распределения расстояний.

    @param fmt Формат обмена данными.
    """
    n = 64
    chords = tuple((i, i + 32) for i in range(32))
    stats = check(n, 3, 1, 0, chords)
    record = dict(n=n, k=3, w=1, l=0, chords=chords, external=(), diameter=stats["diameter"])
    result = export.read(export.encode(record, fmt), fmt)
    assert result["stats"] == stats
    assert sum(result["stats"]["distances"].values()) == 2016


@pytest.mark.parametrize("fmt", FORMATS)
def test_checksum_version_and_diameter(fmt):
    """Выявляет ошибку контрольной суммы, версии или диаметра.

    @param fmt Формат обмена данными.
    """
    data = export.encode(CYLINDER, fmt)
    with pytest.raises(ValueError):
        export.read(data.replace(b"GRE/1", b"GRE/7"), fmt)
    with pytest.raises(ValueError, match="сумма"):
        export.read(data.replace(b'"w":2', b'"w":1'), fmt)
    with pytest.raises(ValueError):
        export.read(data[: len(data) // 2], fmt)
    with pytest.raises(ValueError, match="Диаметр"):
        export.encode(dict(CYLINDER, diameter=3), fmt)


def _signed(meta, payload=b""):
    """Обновляет контрольную сумму специально изменённого входа.

    @param meta Метаданные графа.
    @param payload Двоичная часть записи.
    """

    def dump(x):
        """Сериализует метаданные в порядке вычисления контрольной суммы."""
        return json.dumps(x, sort_keys=True, separators=(",", ":")).encode()

    meta.pop("sha256", None)
    meta["sha256"] = hashlib.sha256(dump(meta) + b"\n" + payload).hexdigest()
    return (payload + b"\n#GRE " if payload else b"") + dump(meta) + b"\n"


@pytest.mark.parametrize("fmt", ["graph6", "sparse6"])
def test_forged_second_wheel(fmt):
    """Обнаруживает подмену второй копии при согласованной контрольной сумме.

    @param fmt Формат обмена данными.
    """
    # Другое колесо во второй копии сохраняет N, K, W, L и число рёбер.
    first, raw = export.encode(CYLINDER, fmt).splitlines()
    graph = nx.from_graph6_bytes(first) if fmt == "graph6" else nx.from_sparse6_bytes(first)
    graph.remove_edges_from((u + 6, v + 6) for u, v in WHEEL["chords"])
    graph.add_edges_from([(6, 9), (7, 10), (8, 11)])
    writer = nx.to_graph6_bytes if fmt == "graph6" else nx.to_sparse6_bytes
    data = _signed(json.loads(raw.removeprefix(b"#GRE ")), writer(graph, header=False).strip())
    with pytest.raises(ValueError, match="копиями"):
        export.read(data, fmt)


def test_forged_json():
    """Проверяет содержательную сверку изменённых полей JSON."""
    data = json.loads(export.encode(CYLINDER, "json"))
    data["stats"]["diametral"] = 1
    with pytest.raises(ValueError, match="Статистика"):
        export.read(_signed(data), "json")
    data = json.loads(export.encode(CYLINDER, "json"))
    data["chords"][0] = [1, 3]
    with pytest.raises(ValueError, match="Разметка"):
        export.read(_signed(data), "json")
    data = json.loads(export.encode(CYLINDER, "json"))
    data["edges"].append([0, 1])
    with pytest.raises(ValueError, match="Кратное"):
        export.read(_signed(data), "json")


def test_export_table_and_analysis(tmp_path):
    """Сопоставляет сводку DuckDB со строками экспортированной таблицы.

    @param tmp_path Временный каталог теста.
    """
    path = tmp_path / "серия.parquet"
    # Синтетическая таблица для проверки точности счётчиков.
    with archive.writer(tmp_path) as db, archive.journal.transaction(db):
        path.write_bytes(export.table(db, "parquet"))
        assert export.analyze(path) == []
        assert list(csv.DictReader(io.StringIO(export.table(db, "csv").decode()))) == []
        p = archive.ensure(db, None, 6, 3)
        q = archive.ensure(db, None, 6, 3, 2, 1, parent=p["id"])
        wheel_id = archive.remember(db, 6, 3, WHEEL["chords"], 2)
        r = archive.ensure(db, None, 6, 3, 2, 1, ref=wheel_id, parent=q["id"])
        count = str(10**120 + 1)
        db.execute(
            """UPDATE tasks SET classes=?, proved=1, complete=1, ub=lb,
                      graphs=1, elapsed=0.25, reason='Серия, проверка' WHERE id=?""",
            (count, r["id"]),
        )
        rows = list(csv.DictReader(io.StringIO(export.table(db, "csv").decode())))
        assert [x["kind"] for x in rows] == ["P", "Q", "R"]
        assert rows[2]["confirmed"] == count
        assert rows[2]["reason"] == "Серия, проверка"
        assert json.loads(rows[0]["cert"]) == json.loads(p["cert"])
        path.write_bytes(export.table(db, "parquet"))
        records = pq.read_table(path).to_pylist()
        assert records[2]["classes"] == count
        assert records[1]["ub"] is None
        stats = export.analyze(path)
        assert [r["kind"] for r in stats] == ["P", "Q", "R"]
        assert stats[0]["open"] == 1 and stats[0]["avg_gap"] is None
        assert stats[2]["proved"] == stats[2]["complete"] == stats[2]["graphs"] == 1
        assert stats[2]["avg_gap"] == 0 and stats[2]["elapsed"] == 0.25
        path.write_bytes(export.table(db, "parquet", {"kind": "R", "proof": "proved"}))
        assert export.analyze(path) == stats[2:]


def test_catalogue_record(tmp_path):
    """Проверяет идентификаторы и позицию представителя в каталоге.

    @param tmp_path Временный каталог теста.
    """
    with archive.writer(tmp_path) as db:
        h = tuple(sorted(set(combinations(range(6), 2)) - set(ring(6))))
        t = archive.ensure(db, None, 6, 5)
        stats = check(6, 5, 1, 0, h)
        archive.publish(db, None, t, [(h, (), 1, stats)], "Конструкция", 0, {}, done=True)
        record = archive.graph(db, t["id"])
        for fmt in FORMATS:
            result = export.read(export.encode(record, fmt), fmt)
            assert result["edges"] == pairs(all_edges(6, 1, h))
            assert result["query_id"] == t["id"]
