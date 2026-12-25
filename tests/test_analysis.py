"""Экспорт реального снимка из временной базы и проверка группировки P и Q."""

import json

import pytest

from engine import analysis, archive, export


@pytest.fixture
def snapshot(tmp_path):
    """Создаёт снимок P, Q и R с большим счётчиком классов и незавершённой задачей.

    @param tmp_path Временный каталог теста.
    """
    source = tmp_path / "снимок.parquet"
    # Синтетические строки для проверки сериализации, вне публичного чтения снимка.
    with archive.writer(tmp_path) as db, archive.journal.transaction(db):
        sid = db.execute("INSERT INTO sessions(started,status) VALUES('test','completed')").lastrowid
        for n in range(4, 17):
            for k in range(3, min(n, 9)):
                if n * k % 2:
                    continue
                p = archive.ensure(db, sid, n, k)
                db.execute(
                    "UPDATE tasks SET ub=lb, proved=1, complete=?, classes=?, method=? WHERE id=?",
                    (int(n % 3 == 0), str(10**25 + 3), "Границы", p["id"]),
                )
                for w, l in ((2, 1), (2, 2), (3, 2)):
                    if n * w * l % 2:
                        continue
                    q = archive.ensure(db, sid, n, k, w, l, parent=p["id"])
                    db.execute(
                        "UPDATE tasks SET ub=lb+?, provisional=?, method=? WHERE id=?",
                        (
                            l,
                            int(n == 4),
                            "Проверка «Q»",
                            q["id"],
                        ),
                    )
        h = archive.remember(db, 4, 3, [(0, 2), (1, 3)], 1)
        r = archive.ensure(db, sid, 4, 3, 2, 1, ref=h)
        db.execute("UPDATE tasks SET method='EXCLUDED_R' WHERE id=?", (r["id"],))
        archive.ensure(db, sid, 18, 3)
        source.write_bytes(export.table(db, "parquet"))
    return source


def test_export_map(snapshot, tmp_path):
    """Проверяет группировку, исключение ветвей R и точность десятичных счётчиков.

    @param snapshot Снимок базы в формате Parquet.
    @param tmp_path Временный каталог теста.
    """
    target = tmp_path / "subdir" / "map.json"
    assert analysis.export_map(snapshot, target) == target
    parsed = json.loads(target.read_text(encoding="utf-8"))
    assert "EXCLUDED_R" not in parsed["methods"]
    assert "Проверка «Q»" in parsed["methods"]
    assert [(w, l) for w, l, _ in parsed["layers"]] == [(1, 0), (2, 1), (2, 2), (3, 2)]
    assert parsed["layers"][0][2][0][5] == str(10**25 + 3)
    assert parsed["layers"][0][2][-1][3] is None
    assert parsed["layers"][1][2][0][4] & 4


def test_protect_source(snapshot, tmp_path):
    """Исключает перезапись исходного файла, в том числе по жёсткой ссылке.

    @param snapshot Снимок базы в формате Parquet.
    @param tmp_path Временный каталог теста.
    """
    before = snapshot.read_bytes()
    alias = tmp_path / "alias.json"
    alias.hardlink_to(snapshot)
    for target in (snapshot, alias, tmp_path / "out.parquet"):
        with pytest.raises(ValueError):
            analysis.export_map(snapshot, target)
    assert snapshot.read_bytes() == before


def test_empty(tmp_path):
    """Проверяет пустой список слоёв для реестра без задач.

    @param tmp_path Временный каталог теста.
    """
    file = tmp_path / "empty.parquet"
    with archive.writer(tmp_path) as db:
        file.write_bytes(export.table(db, "parquet"))
    path = analysis.export_map(file, tmp_path / "map.json")
    assert json.loads(path.read_text(encoding="utf-8"))["layers"] == []


def test_duplicate_point(snapshot, tmp_path):
    """Проверяет сохранность прежнего результата при повторе координат.

    @param snapshot Снимок базы в формате Parquet.
    @param tmp_path Временный каталог теста.
    """
    import pyarrow as pa
    import pyarrow.parquet as pq

    source = pq.read_table(snapshot)
    pq.write_table(pa.concat_tables([source, source]), snapshot)
    dest = tmp_path / "before.json"
    dest.write_text("{}", encoding="utf-8")
    with pytest.raises(ValueError, match="повторяется точка"):
        analysis.export_map(snapshot, dest)
    assert dest.read_text(encoding="utf-8") == "{}"
