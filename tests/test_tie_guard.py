"""Равенство нижней оценки R и лучшей верхней Q не закрывает каталог."""

from engine import _native, archive, audit, solver


def test_equal_bound_keeps_both_parents_open(tmp_path):
    """Запрещает преждевременное закрытие каталога при равенстве границ разных оснований.

    @param tmp_path Временный каталог теста.
    """

    def results(w, h=()):
        """Получает полный перебор для контрольной задачи."""
        out = _native.exact(6, 4, w, w - 1, h, 2, 2000, 512, b"", {"all": True})
        assert out["done"]
        return [
            solver.verified(6, 4, w, w - 1, edges if w == 1 else h, () if w == 1 else edges, d)
            for d, edges in out["solutions"]
        ]

    with archive.writer(tmp_path / "tie") as db:
        db.execute("INSERT INTO sessions(id,started,status) VALUES(1,'test','running')")
        p = archive.ensure(db, 1, 6, 4)
        q = archive.ensure(db, 1, 6, 4, 2, 1, 0, p["id"])
        parents = results(1)
        assert len(parents) == 2
        archive.publish(db, 1, p, parents, "test", 0, {}, True)
        groups = []
        for h, _, d, _ in parents:
            r = archive.ensure(db, 1, 6, 4, 2, 1, archive.remember(db, 6, 4, h, d), q["id"])
            items = results(2, h)
            assert len(items) == 208
            archive.publish(db, 1, r, items[:1], "test", 0, {})
            groups.append((r, items[1:]))

        def expect(classes, complete):
            """Сверяет число классов и признак полноты после очередной публикации."""
            archive.refresh(db, 1, q)
            assert q["proved"] and (q["ub"], int(q["classes"]), q["complete"]) == (2, classes, complete)
            audit.audit(db, q["id"])

        expect(2, 0)
        for (r, remaining), count in zip(groups, (209, 416)):
            archive.publish(db, 1, r, remaining, "test", 0, {}, True)
            expect(count, int(count == 416))
