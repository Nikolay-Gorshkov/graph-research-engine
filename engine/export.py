"""Обмен графами с сохранением разметки и выгрузка таблицы задач."""

import csv
import hashlib
import io
import json
from pathlib import Path

import networkx as nx

from . import archive
from .codec import all_edges, pairs, ring
from .verify import validate, verify_record

## Версия метаданных представителя.
SCHEMA = "GRE/1"
## Префикс второй строки расширенных форматов graph6 и sparse6.
_MARKER = b"#GRE "
## Кодировщики строк графов из NetworkX.
_ENCODE = {"graph6": nx.to_graph6_bytes, "sparse6": nx.to_sparse6_bytes}
## Декодировщики строк графов из NetworkX.
_DECODE = {"graph6": nx.from_graph6_bytes, "sparse6": nx.from_sparse6_bytes}
## Поля графа и его позиции, переносимые в метаданные.
_FIELDS = (
    "n",
    "k",
    "w",
    "l",
    "diameter",
    "wheel_id",
    "parent_id",
    "record_id",
    "task",
    "query_id",
    "index",
    "count",
    "class_key",
    "local_index",
    "numbering",
)


def _dump(obj):
    """Формирует однозначное представление метаданных в UTF-8.

    @param obj Сериализуемая запись.
    """
    return json.dumps(
        obj, ensure_ascii=False, sort_keys=True, separators=(",", ":"), allow_nan=False
    ).encode("utf-8")


def _checksum(meta, payload):
    """Вычисляет контрольную сумму метаданных и графической части файла.

    @param meta Метаданные графа.
    @param payload Двоичная часть записи.
    """
    return hashlib.sha256(_dump(meta) + b"\n" + payload).hexdigest()


def _validate(meta):
    """Проверяет параметры и пределы формата до декодирования графа.

    @param meta Метаданные графа.
    """
    n, k, w, l = (meta.get(key) for key in "nkwl")
    validate(n, k, w, l)
    if n * w > 4096:
        raise ValueError("Граф превышает предел сборки в 4096 вершин")
    d = meta.get("diameter")
    if type(d) is not int or not 1 <= d < n * w:
        raise ValueError("Некорректный диаметр")
    for key in ("wheel_id", "parent_id", "record_id", "task", "query_id"):
        if meta.get(key) is not None and (type(meta[key]) is not int or meta[key] < 1):
            raise ValueError(f"Некорректный идентификатор {key}")
    if w > 1 and "wheel_id" in meta and "parent_id" in meta and meta["wheel_id"] != meta["parent_id"]:
        raise ValueError("Не совпадают ссылки на родителя")
    if w == 1 and meta.get("parent_id") is not None:
        raise ValueError("У колеса нет родителя")
    for key in ("index", "count", "local_index"):
        if key in meta and (
            not isinstance(meta[key], str) or not meta[key].isascii() or not meta[key].isdigit()
        ):
            raise ValueError(f"Некорректный номер {key}")
    if "local_index" in meta and (
        "index" not in meta
        or int(meta["local_index"]) > int(meta["index"])
        or (meta.get("task") == meta.get("query_id") and meta["local_index"] != meta["index"])
    ):
        raise ValueError("Неверная локальная позиция")
    if "count" in meta and not 0 <= int(meta.get("index", "0")) < int(meta["count"]):
        raise ValueError("Номер графа за пределами каталога")


def encode(record, fmt):
    """Сериализует проверенный граф с разметкой GRE/1.

    @param record Данные одного представителя.
    @param fmt Формат обмена данными.
    @return Байты JSON или стандартная строка graph6 либо sparse6 с метаданными во второй строке.
    """
    if fmt not in ("json", *_ENCODE):
        raise ValueError("Неизвестный формат графа")
    meta = {key: record[key] for key in _FIELDS if key in record}
    meta.update(schema=SCHEMA, format=fmt)
    _validate(meta)
    try:
        # Используем независимый проверяющий модуль и вычисляем статистику заново.
        stats = verify_record(record)
        h = pairs(record["chords"])
        ext = pairs(record.get("external", ()))
    except (TypeError, KeyError) as exc:
        raise ValueError("Некорректная запись графа") from exc
    edges = all_edges(record["n"], record["w"], h, ext)
    if fmt == "json":
        # Ключи гистограмм в JSON строковые, в Python они были целыми.
        meta.update(chords=h, external=ext, edges=edges, stats=json.loads(_dump(stats)))
        payload = b""
    else:
        graph = nx.Graph()
        graph.add_nodes_from(range(record["n"] * record["w"]))
        graph.add_edges_from(edges)
        payload = _ENCODE[fmt](graph, header=False).rstrip(b"\n")
    meta["sha256"] = _checksum(meta, payload)
    return (payload + b"\n" + _MARKER if payload else b"") + _dump(meta) + b"\n"


def _parse_graph(payload, fmt, size):
    """Разбирает стандартную запись графа и проверяет число его вершин.

    @param payload Двоичная часть записи.
    @param fmt Формат обмена данными.
    @param size Число вершин графа.
    """
    # Проверим размер до выделения узлов декодером. Поддерживаем короткий
    # префикс порядка до 62 включительно и четырёхбайтный до лимита сборки.
    prefix = b":" if fmt == "sparse6" else b""
    if size <= 62:
        prefix += bytes([size + 63])
    else:
        prefix += b"~" + bytes([63 + ((size >> i) & 63) for i in (12, 6, 0)])
    if not payload.startswith(prefix):
        raise ValueError("Число вершин в графе расходится с параметрами")
    try:
        graph = _DECODE[fmt](payload)
    except (nx.NetworkXException, IndexError, ValueError) as exc:
        raise ValueError("Испорченная запись графа") from exc
    if graph.is_multigraph() or nx.number_of_selfloops(graph):
        raise ValueError("Ожидался простой граф")
    if _ENCODE[fmt](graph, header=False).rstrip(b"\n") != payload:
        raise ValueError("Повреждены данные или заполнение последнего байта")
    return pairs(graph.edges())


def _object(items):
    """Отклоняет повторяющиеся имена полей JSON.

    @param items Последовательность пар имён и значений.
    """
    result = dict(items)
    if len(result) != len(items):
        raise ValueError("Повторяющийся ключ в метаданных")
    return result


def read(data: bytes, fmt) -> dict:
    """Восстанавливает цикл, хорды и внешние рёбра, сверяет все копии и пересчитывает диаметр.

    @param data Содержимое файла в байтах.
    @param fmt Формат обмена данными.
    @return Проверенная запись представителя, включая восстановленную разметку.
    """
    if fmt == "json":
        payload, raw = b"", data
    elif fmt in _DECODE:
        lines = data.splitlines()
        if len(lines) != 2 or not lines[1].startswith(_MARKER):
            raise ValueError("Ожидаются граф и строка метаданных #GRE")
        payload, raw = lines[0], lines[1][len(_MARKER) :]
    else:
        raise ValueError("Неизвестный формат графа")
    try:
        meta = json.loads(raw, object_pairs_hook=_object)
    except (UnicodeError, json.JSONDecodeError) as exc:
        raise ValueError("Ошибка JSON в описании графа") from exc
    if not isinstance(meta, dict) or meta.get("schema") != SCHEMA or meta.get("format") != fmt:
        raise ValueError("Не совпадает формат или версия записи")
    if meta.pop("sha256", None) != _checksum(meta, payload):
        raise ValueError("Контрольная сумма записи не совпадает")
    _validate(meta)
    n = meta["n"]
    try:
        full = meta["edges"] if fmt == "json" else _parse_graph(payload, fmt, n * meta["w"])
        # Первый цикл определяет F₁. Остальные копии проверит verify_record(full).
        cycle = set(ring(n))
        edges = pairs(full)
        chords = tuple((u, v) for u, v in edges if v < n and (u, v) not in cycle)
        external = tuple((u, v) for u, v in edges if u // n != v // n)
        record = {key: meta[key] for key in _FIELDS if key in meta}
        record.update(chords=chords, external=external, edges=edges)
        stats = verify_record(record)
        if "class_key" in record:
            from .journal import digest

            key = digest([1, [record[x] for x in "nkwl"], chords, external])
            if record.get("record_id") is None and "local_index" in record:
                from .codec import virtual_rank

                if record["w"] != 2 or int(record["local_index"]) != virtual_rank(n, record["l"], external):
                    raise ValueError("Неверный номер неявного класса")
            if record["class_key"] != key or record.get("numbering") != "GRE1":
                raise ValueError("Ключ представителя не соответствует рёбрам")
        if fmt == "json":
            if _dump(meta["chords"]) != _dump(chords) or _dump(meta["external"]) != _dump(external):
                raise ValueError("Разметка рёбер не совпадает с графом")
            if _dump(meta["stats"]) != _dump(json.loads(_dump(stats))):
                raise ValueError("Статистика не совпадает с графом")
        record["stats"] = stats
        return record
    except (KeyError, TypeError) as exc:
        raise ValueError("Не удалось восстановить рёбра графа") from exc


# Числа классов могут быть сколь угодно длинными. Сохраняем их десятичными
# строками, включая пустые таблицы, чтобы схема не зависела от первой порции.
## Столбцы выгрузки задач в порядке записи.
_COLUMNS = {
    "id": "int64",
    "kind": "string",
    "stage": "int64",
    "n": "int64",
    "k": "int64",
    "w": "int64",
    "l": "int64",
    "ref": "int64",
    "parent": "int64",
    "lb": "int64",
    "ub": "int64",
    "proved": "bool",
    "complete": "bool",
    "provisional": "bool",
    "classes": "string",
    "confirmed": "string",
    "assurance": "string",
    "graphs": "int64",
    "implicit": "bool",
    "reason": "string",
    "cert": "string",
    "method": "string",
    "elapsed": "float64",
    "attempts": "int64",
    "nodes": "int64",
    "steps": "int64",
    "changed": "float64",
    "touched": "float64",
    "created": "int64",
    "version": "string",
}


def _batches(db, filters):
    """Выдаёт порции строк таблицы с учётом заданных фильтров.

    @param db Соединение SQLite с реестром.
    @param filters Ограничения на поля задачи.
    """
    params = {"all": 1, **(filters or {})}
    offset = 0
    while True:
        page = archive.list_tasks(db, params, limit=1024, offset=offset)
        rows = page["rows"]
        if not rows:
            return
        for row in rows:
            row["cert"] = archive.js(row["cert"])
        yield rows
        offset += len(rows)
        if offset >= page["count"]:
            return


def table(db, fmt, filters=None) -> bytes:
    """Выгружает таблицу задач, включая по умолчанию ветви R.

    @param db Соединение SQLite с реестром.
    @param fmt Формат обмена данными.
    @param filters Ограничения на поля задачи.
    @return Байты файла CSV или Parquet.
    """
    if fmt == "csv":
        sink = io.StringIO(newline="")
        writer = csv.DictWriter(sink, fieldnames=_COLUMNS, extrasaction="ignore")
        writer.writeheader()
        for rows in _batches(db, filters):
            writer.writerows(rows)
        return sink.getvalue().encode("utf-8")
    if fmt != "parquet":
        raise ValueError("Неизвестный формат таблицы")
    import pyarrow as pa
    import pyarrow.parquet as pq

    schema = pa.schema(list(_COLUMNS.items()), metadata={"schema": SCHEMA})
    buffer = pa.BufferOutputStream()
    with pq.ParquetWriter(buffer, schema, compression="zstd") as writer:
        for rows in _batches(db, filters):
            writer.write_table(pa.Table.from_pylist(rows, schema=schema))
    return buffer.getvalue().to_pybytes()


def analyze(path) -> list[dict]:
    """Вычисляет сводку по Parquet отдельно для каждой пары этапа и типа задачи.

    @param path Путь к локальной выгрузке Parquet.
    @return Список сводных строк, сгруппированных по этапу и виду задачи.
    """
    import duckdb

    file = Path(path).resolve(strict=True)
    if not file.is_file():
        raise ValueError("Укажите локальный файл Parquet")
    with duckdb.connect(":memory:") as db:
        cursor = db.execute(
            """
            SELECT stage, kind, COUNT(*) AS tasks,
                   COUNT(*) FILTER (WHERE proved) AS proved,
                   COUNT(*) FILTER (WHERE NOT proved) AS open,
                   COUNT(*) FILTER (WHERE complete) AS complete,
                   COUNT(*) FILTER (WHERE provisional) AS provisional,
                   SUM(graphs) AS graphs, SUM(elapsed) AS elapsed,
                   AVG(ub - lb) AS avg_gap, MAX(ub - lb) AS max_gap
            FROM read_parquet(?)
            GROUP BY stage, kind
            ORDER BY stage, kind
        """,
            [str(file)],
        )
        columns = [column[0] for column in cursor.description]
        return [dict(zip(columns, row)) for row in cursor.fetchall()]
