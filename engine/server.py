"""Локальная панель без сетевых зависимостей."""

import json
import re
import webbrowser
from contextlib import closing
from http.server import BaseHTTPRequestHandler, ThreadingHTTPServer
from pathlib import Path
from urllib.parse import parse_qsl, urlsplit

from . import archive
from .control import Controller

WEB = Path(__file__).resolve().parents[1] / "web"
TYPES = {
    "css": "text/css",
    "js": "text/javascript",
    "html": "text/html",
    "json": "application/json",
    "csv": "text/csv",
    "md": "text/plain",
    "graph6": "application/octet-stream",
    "sparse6": "application/octet-stream",
    "parquet": "application/vnd.apache.parquet",
}


class Handler(BaseHTTPRequestHandler):
    def log_message(self, *args):
        pass

    def send(self, data, fmt="json", code=200, name=None):
        data = data if isinstance(data, bytes) else archive.js(data).encode()
        self.send_response(code)
        self.send_header("Content-Type", TYPES[fmt] + "; charset=utf-8")
        self.send_header("Content-Length", str(len(data)))
        self.send_header("Cache-Control", "no-store")
        self.send_header("X-Content-Type-Options", "nosniff")
        self.send_header(
            "Content-Security-Policy",
            "default-src 'self'; style-src 'self' 'unsafe-inline'; frame-ancestors 'none'; base-uri 'none'",
        )
        if name:
            self.send_header("Content-Disposition", f'attachment; filename="{name}.{fmt}"')
        self.end_headers()
        self.wfile.write(data)

    def do_GET(self):
        try:
            self.handle_action()
        except (BrokenPipeError, ConnectionResetError):
            return
        except Exception as e:
            self.send({"error": str(e)}, code=400)

    do_POST = do_GET

    def handle_action(self):
        control = self.server.control
        url = urlsplit(self.path)
        path = url.path
        params = dict(parse_qsl(url.query))
        port = self.server.server_port
        host = self.headers.get("Host", "")
        if (
            host not in (f"127.0.0.1:{port}", f"localhost:{port}")
            or self.headers.get("Origin", "http://" + host) != "http://" + host
        ):
            return self.send({"error": "Только локальный доступ"}, code=403)
        if self.command == "POST":
            size = int(self.headers.get("Content-Length", 0))
            if not 0 < size <= 65536 or self.headers.get_content_type() != "application/json":
                raise ValueError("Ожидается JSON")
            data = json.loads(self.rfile.read(size))
            if not isinstance(data, dict):
                raise ValueError("Нужны параметры запуска")
            if path == "/api/start":
                return self.send({"session": control.start(data)})
            if path == "/api/control":
                return self.send({"session": control.control(**data)})
        elif path == "/api/status" and params.get("results") != "1":
            return self.send(control.snapshot())
        elif path in ("/api/status", "/api/results"):
            limit = min(500, max(1, int(params.get("limit", 50))))
            offset = max(0, int(params.get("offset", 0)))
            if path == "/api/status":
                return self.send(control.snapshot(results=(params, limit, offset)))
            with closing(archive.connect(control.root)) as db:
                page = archive.list_tasks(db, params, limit, offset)
            return self.send(page)
        elif path in ("/", "/index.html", "/app.js", "/style.css"):
            f = WEB / ("index.html" if path == "/" else path[1:])
            return self.send(f.read_bytes(), f.suffix[1:])
        elif re.fullmatch(r"/reports/\d+\.(md|json)", path):
            f = control.root / path[1:]
            return self.send(f.read_bytes(), f.suffix[1:])
        elif path in ("/api/graph", "/api/export"):
            if path == "/api/export":
                from . import export

                fmt = params.get("format", "json")
                if fmt in ("csv", "parquet"):
                    with closing(archive.connect(control.root)) as db:
                        table = export.table(db, fmt, params)
                    return self.send(table, fmt, name="results")
                if fmt not in ("json", "graph6", "sparse6"):
                    raise ValueError("Неподдерживаемый тип файла")
            with closing(archive.connect(control.root)) as db:
                record = archive.graph(
                    db, int(params["id"]), params.get("index", 0), class_key=params.get("class_key")
                )
            if path == "/api/graph":
                return self.send(record)
            return self.send(
                export.encode(record, fmt),
                fmt,
                name=f"graph-{record['query_id']}-{record['index']}",
            )
        self.send({"error": "Адрес не найден"}, code=404)


def make_server(root, port=0):
    server = ThreadingHTTPServer(("127.0.0.1", port), Handler)
    try:
        server.control = Controller(root)
        return server
    except Exception:
        server.server_close()
        raise


def serve(root, port, show):
    with make_server(root, port) as server:
        url = f"http://127.0.0.1:{server.server_port}/"
        print(f"Панель {url}\nХранилище {server.control.root}\nCtrl+C для сохранения и выхода", flush=True)
        if show:
            webbrowser.open(url)
        try:
            server.serve_forever()
        except KeyboardInterrupt:
            pass
        finally:
            server.control.close()
