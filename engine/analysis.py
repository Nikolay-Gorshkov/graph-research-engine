"""Группировка результатов P и Q по числу слоёв и внешней степени."""

import json
from pathlib import Path
from tempfile import NamedTemporaryFile

## Обязательные столбцы таблицы Parquet для построения карты.
_REQUIRED = (
    "kind",
    "n",
    "k",
    "w",
    "l",
    "lb",
    "ub",
    "proved",
    "complete",
    "provisional",
    "classes",
    "method",
)


def _payload(file):
    """Группирует точки P и Q по паре (W, L), проверяя статусы и уникальность координат.

    @param file Локальный снимок Parquet.
    """
    import pyarrow.parquet as pq

    methods, reasons, layers = {}, {}, {}
    points = set()
    with pq.ParquetFile(file) as parquet:
        names = set(parquet.schema_arrow.names)
        missing = set(_REQUIRED) - names
        if missing:
            raise ValueError("Не хватает полей Parquet — " + ", ".join(sorted(missing)))
        cols = list(_REQUIRED) + [name for name in ("implicit", "reason") if name in names]
        for batch in parquet.iter_batches(columns=cols, batch_size=4096):
            for r in batch.to_pylist():
                if r["kind"] == "R":
                    continue
                n, k, w, l = (r[c] for c in "nkwl")
                if (
                    r["kind"] not in ("P", "Q")
                    or (r["kind"] == "P" and (w, l) != (1, 0))
                    or (r["kind"] == "Q" and (w < 2 or l < 1))
                ):
                    raise ValueError("Тип задачи не совпадает с параметрами слоя")
                key = (n, k, w, l)
                if key in points:
                    raise ValueError(f"В снимке повторяется точка {key}")
                points.add(key)
                if (
                    (r["ub"] is not None and r["lb"] > r["ub"])
                    or (r["proved"] and (r["provisional"] or r["ub"] is None or r["lb"] != r["ub"]))
                    or (r["complete"] and not r["proved"])
                ):
                    raise ValueError(f"Противоречивые границы или статус в точке {key}")
                flags = (
                    int(bool(r["proved"]))
                    | 2 * bool(r["complete"])
                    | 4 * bool(r["provisional"])
                    | 8 * bool(r.get("implicit"))
                )
                m = methods.setdefault(r["method"] or "—", len(methods))
                why = reasons.setdefault(r.get("reason") or "", len(reasons))
                # Сохраняем десятичные строки без потери точности при чтении JSON.
                number = "—" if r["classes"] is None else str(r["classes"])
                layers.setdefault((w, l), []).append([n, k, r["lb"], r["ub"], flags, number, m, why])
    return dict(
        name=file.name,
        methods=list(methods),
        reasons=list(reasons),
        layers=[[w, l, sorted(values)] for (w, l), values in sorted(layers.items())],
    )


def export_map(path, output):
    """Записывает карту параметров в JSON с атомарной заменой файла.

    @param path Исходная таблица Parquet.
    @param output Путь для записи результата.
    @return Абсолютный путь к записанной карте.
    """
    file = Path(path).expanduser().resolve(strict=True)
    target = Path(output).expanduser().resolve()
    if not file.is_file():
        raise ValueError("Укажите локальный файл Parquet")
    if target == file or (target.exists() and target.samefile(file)):
        raise ValueError("Путь карты совпадает с исходным Parquet")
    if target.suffix.lower() != ".json":
        raise ValueError("Для карты параметров укажите выходной файл .json")
    data = _payload(file)
    target.parent.mkdir(parents=True, exist_ok=True)
    stream = NamedTemporaryFile(dir=target.parent, delete=False, mode="w", encoding="utf-8")
    temp = Path(stream.name)
    try:
        with stream:
            json.dump(data, stream, ensure_ascii=False, allow_nan=False, indent=2)
            stream.write("\n")
        temp.replace(target)
    finally:
        temp.unlink(missing_ok=True)
    return target
