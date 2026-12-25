"""Панель читает итоги и таблицу в одном снимке, независимо от нового COMMIT."""

import json
from http.client import HTTPConnection
from threading import Thread

import pytest

from engine import archive, audit, journal, solver
from engine.control import Controller
from engine.server import make_server


def test_panel_snapshot(tmp_path, monkeypatch):
    control = Controller(tmp_path)
    totals, original = archive.totals, audit.audit
    checked = []

    def count(db, *args, **kwargs):
        checked.append(db)
        return original(db, *args, **kwargs)

    def revise(db):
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


def test_panel_routes(tmp_path):
    with archive.writer(tmp_path) as db, db:
        for n in (6, 8, 10):
            archive.ensure(db, None, n, 3)

    def read(path, status=200, **headers):
        conn = HTTPConnection("127.0.0.1", server.server_port, timeout=5)
        try:
            conn.request("GET", "/api/" + path, headers=headers)
            response = conn.getresponse()
            assert response.status == status
            return json.loads(response.read())
        finally:
            conn.close()

    with make_server(tmp_path) as server:
        thread = Thread(target=server.serve_forever, args=(0.01,))
        thread.start()
        try:
            assert "results" not in read("status")
            for query in ("limit=1&offset=1", "limit=0&offset=-1", "n=8", "kind=Q", "offset=5"):
                view = read("status?results=1&" + query)
                assert view["total"]["tasks"] == 3
                assert view["results"] == read("results?" + query)
            assert read("status?results=1&limit=x", 400)["error"]
            assert read("status?results=1", 403, Origin="http://example.invalid")["error"]
        finally:
            server.shutdown()
            thread.join()
            server.control.close()
