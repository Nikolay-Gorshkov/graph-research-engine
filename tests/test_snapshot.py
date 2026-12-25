"""Согласованность итогов и выборки при записи в соседней транзакции."""

import pytest

from engine import archive, audit, journal, solver
from engine.control import Controller


def test_snapshot_during_commit(tmp_path, monkeypatch):
    """Сверяет сводку и строки при записи в соседнем соединении.

    @param tmp_path Временный каталог теста.
    @param monkeypatch Временная замена проверяемых функций и параметров.
    """
    control = Controller(tmp_path)
    totals, original = archive.totals, audit.audit
    checked = []

    def count(db, *args, **kwargs):
        """Учитывает число полных проверок снимка."""
        checked.append(db)
        return original(db, *args, **kwargs)

    def revise(db):
        """Меняет содержимое базы из соединения записи между двумя запросами читателя."""
        result = totals(db)
        with writer:
            if result["tasks"] == 0:
                wheel = archive.ensure(writer, None, 6, 3)
                graph = solver.verified(6, 3, 1, 0, ((0, 2), (1, 4), (3, 5)), ())
                archive.publish(writer, None, wheel, [graph], "пример", 0, {})
            else:
                with journal.transaction(writer):
                    writer.execute("UPDATE tasks SET complete=1")
        return result

    with archive.writer(tmp_path) as writer:
        monkeypatch.setattr(archive, "totals", revise)
        monkeypatch.setattr(audit, "audit", count)
        for expected in (0, 1):
            view = control.snapshot(results=({}, 6, 0))
            assert view["total"]["tasks"] == view["results"]["count"] == expected
            assert len(view["results"]["rows"]) == expected
            assert len(checked) == expected + 1
        with pytest.raises(ValueError, match="основания полноты"):
            control.snapshot(results=({}, 6, 0))
        assert len(checked) == 3
