"""Атомарные снимки и сводки вычислительных сессий."""

import json
import os
import platform
import sys
from datetime import datetime

import psutil

from . import __version__
from .archive import delta, js, one, totals


def now():
    """Возвращает местное время с часовым поясом и точностью до микросекунд."""
    return datetime.now().astimezone().isoformat(timespec="microseconds")


def host():
    """Собирает сведения о среде и контрольную сумму загруженного расширения."""
    import hashlib
    from pathlib import Path

    from . import _native

    binary = Path(_native.__file__)
    return dict(
        os=platform.platform(),
        cpu=platform.machine(),
        cores=os.cpu_count(),
        ram=psutil.virtual_memory().total,
        python=sys.version,
        version=__version__,
        kernel_sha256=hashlib.sha256(binary.read_bytes()).hexdigest(),
    )


def atomic(path, data):
    """Записывает байты во временный файл и заменяет целевой файл после синхронизации.

    @param path Путь к файлу.
    @param data Байты сохраняемой записи.
    """
    temp = path.with_suffix(path.suffix + ".tmp")
    with temp.open("wb") as f:
        f.write(data)
        f.flush()
        os.fsync(f.fileno())
    temp.replace(path)


def summary(db, root, sid):
    """Формирует сводку сессии по изменениям, улучшениям и оставшимся задачам.

    @param db Соединение SQLite с реестром.
    @param root Каталог реестра и отчётов.
    @param sid Номер вычислительной сессии.
    """
    s = one(db, "SELECT * FROM sessions WHERE id=?", sid)
    for k in ("host", "config", "baseline", "resources"):
        s[k] = json.loads(s[k])
    s["after"] = totals(db)
    d = s["delta"] = delta(db, sid)
    select = """SELECT t.id,t.kind,t.n,t.k,t.w,t.l,t.ref,t.lb,t.ub,t.proved,t.provisional,t.complete,t.classes,t.method
        FROM changes c JOIN tasks t ON t.id=c.task WHERE c.session=? AND """
    s["highlights"] = [
        dict(x)
        for x in db.execute(
            select
            + """(t.proved>c.proved OR t.ub<c.ub OR t.complete>c.complete)
                     ORDER BY t.n*t.w DESC LIMIT 20""",
            (sid,),
        )
    ]
    s["open"] = [
        dict(x) for x in db.execute(select + "NOT t.proved ORDER BY t.n,t.k,t.w,t.l LIMIT 30", (sid,))
    ]
    s["next"] = (
        "Продолжить открытые интервалы в режиме доказательства."
        if s["open"]
        else "Для установленных минимумов можно продолжить перечисление классов."
    )
    text = [
        f"# Сессия №{sid}",
        "",
        f"{s['started']} — {s['ended']} · {s['elapsed']:.3f} с",
        f"\n{s['status']} · {s['message']}",
        "",
        "Статусы получены движком GRE. Для независимого подтверждения нужен отдельный протокол проверки.",
        "",
        "## Изменения",
        "",
        "| Показатель | Значение |",
        "|---|---:|",
    ]
    for key, label in dict(
        processed="Обработанные задачи",
        tasks="Новые задачи",
        proved="Новые доказанные минимумы",
        upper="Сниженные верхние границы",
        lower="Повышенные нижние границы",
        complete="Закрытые каталоги",
        graphs="Новые записи графов",
        classes="Новые подтверждённые классы по родителям",
    ).items():
        text.append(f"| {label} | {d[key]} |")
    for title, key in [("Результаты", "highlights"), ("Открытые интервалы", "open")]:
        text += ["", "## " + title, ""]
        if not s[key]:
            text += ["Нет записей."]
            continue
        text += [
            "| № | Задача | N | K | W | L | Низ | Верх | Классы | Статус |",
            "|---:|---|---:|---:|---:|---:|---:|---:|---:|---|",
        ]
        for t in s[key]:
            status = (
                "условно"
                if t["provisional"]
                else "полный каталог"
                if t["complete"]
                else "доказано"
                if t["proved"]
                else "поиск"
            )
            text.append(
                "| "
                + " | ".join(
                    str(t[k] if t[k] is not None else "…") for k in "id kind n k w l lb ub classes".split()
                )
                + " | "
                + status
                + " |"
            )
    text += [
        "",
        "Показаны до 20 результатов и до 30 открытых интервалов. Условная верхняя оценка относится к текущему колесу.",
        "",
        s["next"],
        "",
        "## Условия и сравнение",
        "",
        "```json",
        json.dumps(
            {k: s[k] for k in ("config", "resources", "host", "baseline", "after")},
            ensure_ascii=False,
            indent=2,
        ),
        "```",
        "",
    ]
    folder = root / "reports"
    folder.mkdir(exist_ok=True)
    atomic(folder / f"{sid}.json", js(s).encode())
    atomic(folder / f"{sid}.md", "\n".join(text).encode())
    db.execute("UPDATE sessions SET report=? WHERE id=?", (f"/reports/{sid}.md", sid))
