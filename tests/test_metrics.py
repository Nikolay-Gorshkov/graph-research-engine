"""Проверка кэша метрик на изменённых строках и при смене источника."""

import sys

import pytest

from engine import archive, audit, solver, verify

## Хорды колеса с треугольниками.
H = ((0, 2), (1, 4), (3, 5))
## Хорды двудольного основания того же порядка и степени.
OTHER = ((0, 3), (1, 4), (2, 5))


def populate(db, chords):
    """Наполняет тестовый реестр выбранными колёсами.

    @param db Соединение SQLite с реестром.
    @param chords Хорды одной копии колеса.
    """
    db.execute("INSERT INTO sessions(id,started,status) VALUES(1,'test','running')")
    p = archive.ensure(db, 1, 6, 3)
    items = [solver.verified(6, 3, 1, 0, h, ()) for h in chords]
    archive.publish(db, 1, p, items, "test", 0, {}, len(chords) == 2)
    return p["id"]


def test_metrics_scoped_to_one_audit(tmp_path, monkeypatch):
    """Проверяет ограничение кэша метрик одним вызовом аудита.

    @param tmp_path Временный каталог теста.
    @param monkeypatch Временная замена проверяемых функций и параметров.
    """
    calls = []
    check = verify.check

    def counted(*args, **kwargs):
        """Учитывает обращения к полной проверке колеса."""
        calls.append(args[4])
        return check(*args, **kwargs)

    monkeypatch.setattr(verify, "check", counted)
    for i, h in enumerate((H, OTHER)):
        with archive.writer(tmp_path / str(i)) as db:
            tid = populate(db, [h])
            encoded = archive.js(check(6, 3, 1, 0, h))
            first = sys.getsizeof({1: None}) + sys.getsizeof(encoded)
            for limit, count in ((0, 2), (80, 2), (first - 1, 2), (2048, 1)):
                monkeypatch.setattr(audit, "_METRIC_BYTES", limit)
                for target in (None, tid):
                    calls.clear()
                    assert audit.audit(db, target)["graphs"] == 1
                    assert calls == [h] * count


@pytest.mark.parametrize(
    "change",
    ["stats='{}'", "d=d+1", "key=X'01'", "checksum=X'01'", "e=X'01'", "wheel=(SELECT max(id) FROM wheels)"],
)
def test_wheel_row_is_still_checked(tmp_path, monkeypatch, change):
    """Требует сверки исходной строки даже при наличии метрик в кэше.

    @param tmp_path Временный каталог теста.
    @param monkeypatch Временная замена проверяемых функций и параметров.
    @param change Изменение проверяемой записи.
    """
    with archive.writer(tmp_path / "damage") as db:
        tid = populate(db, [H])
        archive.remember(db, 6, 3, OTHER, 2)
        db.execute("UPDATE graphs SET " + change + " WHERE id=(SELECT min(id) FROM graphs)")
        # Диагностика конкретной строки до финальной проверки журнала.
        failures = []
        for limit in (0, 2048):
            monkeypatch.setattr(audit, "_METRIC_BYTES", limit)
            for target in (None, tid):
                with pytest.raises(ValueError) as err:
                    audit.audit(db, target)
                failures.append(str(err.value))
        assert len(set(failures)) == 1 and "ревиз" not in failures[0]


def test_wheel_identity_checked_after_decode(tmp_path, monkeypatch):
    """Проверяет распознавание чужого основания после декодирования.

    @param tmp_path Временный каталог теста.
    @param monkeypatch Временная замена проверяемых функций и параметров.
    """
    with archive.writer(tmp_path / "wrong-h") as db:
        populate(db, [H, OTHER])
        decode = archive.decode

        def swapped(conn, obj):
            """Подставляет другое основание при чтении записи."""
            record = decode(conn, obj)
            return dict(record, chords=OTHER)

        monkeypatch.setattr(archive, "decode", swapped)
        with pytest.raises(ValueError, match="Граф P"):
            audit.audit(db)


@pytest.mark.parametrize("corrupt", [False, True])
def test_metrics_released_even_when_audit_fails(tmp_path, monkeypatch, corrupt):
    """Проверяет освобождение данных при аварийном выходе из проверки.

    @param tmp_path Временный каталог теста.
    @param monkeypatch Временная замена проверяемых функций и параметров.
    @param corrupt Вариант искажения записи.
    """
    # Удерживаем те же ссылки, что и вложенная рекурсивная функция visit.
    retained = []
    original = archive.decode

    def observe(*args):
        """Регистрирует обращения во время аудита."""
        retained.append(sys._getframe(1).f_locals["metrics"])
        assert retained[-1]
        if corrupt:
            raise ValueError("Ошибка после заполнения буфера")
        return original(*args)

    with archive.writer(tmp_path / "life") as db:
        populate(db, [H])
        monkeypatch.setattr(archive, "decode", observe)
        if corrupt:
            with pytest.raises(ValueError, match="после заполнения"):
                audit.audit(db)
        else:
            audit.audit(db)
        assert retained and all(not entry for entry in retained)
