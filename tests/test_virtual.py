"""Сопоставление неявных каталогов с перечислением классов и пороговой проверкой."""

from contextlib import closing
from itertools import permutations

import pytest

from engine import _native, archive, audit, codec, verify
from engine.control import Controller


def test_virtual_catalog_all_61626(tmp_path):
    """Проверяет все 61 626 позиций контрольного неявного каталога.

    @param tmp_path Временный каталог теста.
    """
    c = Controller(tmp_path)
    c.start(dict(mode="target", n=8, k=3, w=2, l=1, seconds=5, threads=1, strategy="catalog"))
    assert c.wait() == "completed"
    with closing(archive.connect(tmp_path)) as db:
        q = archive.list_tasks(db, dict(kind="Q"))["rows"][0]
        rs = archive.list_tasks(db, dict(kind="R"))["rows"]
        assert q["complete"] and q["classes"] == "61626" and len(rs) == 3
        assert audit.audit(db)["implicit"] == 3
        for parent, r in enumerate(rs):
            h = archive.wheel(db, r["ref"])[0]
            cnt = int(r["classes"])
            assert cnt == 20542
            # Независимый полный перебор без формулы и отсечений по расстоянию.
            out = _native.exact(
                8, 3, 2, 1, h, 16, 4000, 50000, b"", dict(all=True, prune=False, symmetry=False)
            )
            assert out["done"] and all(d == 3 for d, e in out["solutions"])
            real = {tuple(e) for d, e in out["solutions"]}
            virtual = {codec.virtual_at(8, 1, i) for i in range(cnt)}
            assert virtual == real
            for i in (0, 100, cnt - 1):
                obj = archive.graph(db, q["id"], parent * cnt + i)
                assert codec.virtual_rank(8, 1, obj["external"]) == i
                assert verify.verify_record(obj)["diameter"] == 3


@pytest.mark.parametrize("n,k", [(4, 3), (5, 4), (6, 3), (7, 4), (8, 3)])
def test_complement_classes(n, k):
    """Сопоставляет классы паросочетаний с классами их дополнений.

    @param n Число вершин в колесе.
    @param k Степень вершины внутри колеса.
    """
    h = _native.search(n, k, 1, 0, [], [], 0, 0, 0, 1)["chords"]
    full = {(x, y + n) for x in range(n) for y in range(n)}
    keys = set()
    for perm in permutations(range(n)):
        e = full - {(x, n + y) for x, y in enumerate(perm)}
        index = codec.virtual_rank(n, n - 1, list(e))
        if index not in keys:
            got = codec.virtual_at(n, n - 1, index)
            assert got == tuple(_native.canon(n, 2, list(e)))
            assert _native.diameter(2 * n, codec.all_edges(n, 2, h, got)) == 2
        keys.add(index)
    assert keys == set(range(codec.implicit_count(n)))


def test_joint_sat_proves_but_does_not_close_catalog(tmp_path, monkeypatch):
    """Проверяет доказанный минимум при неполном перечислении классов.

    @param tmp_path Временный каталог теста.
    """
    # Для испытания прежнего SAT-маршрута отключаем явную конструкцию.
    # Оба стандартных пути без подмены проверены в test_prism.py.
    monkeypatch.setattr("engine.prism.applies", lambda *args: False)
    c = Controller(tmp_path)
    c.start(dict(n=6, k=3, w=2, l=1, threads=1, strategy="proof", slice_ms=500, seconds=3))
    assert c.wait() == "completed"
    with closing(archive.connect(tmp_path)) as db:
        q = archive.list_tasks(db, dict(kind="Q"))["rows"][0]
        assert q["proved"] and q["ub"] == 2 and not q["complete"]
        assert audit.audit(db)["artifacts"] == 1
    c.start(dict(n=6, k=3, w=2, l=1, threads=1, strategy="catalog", seconds=3))
    assert c.wait() == "completed"
    with closing(archive.connect(tmp_path)) as db:
        q = archive.list_tasks(db, dict(kind="Q"))["rows"][0]
        assert q["complete"] and q["classes"] == "21"
