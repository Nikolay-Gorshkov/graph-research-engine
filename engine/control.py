"""Управление вычислительной сессией, остановкой и сохранением состояния."""

import json
import os
import shutil
import threading
import time
import traceback
from concurrent.futures import ThreadPoolExecutor
from contextlib import closing
from datetime import datetime
from pathlib import Path

import psutil

from . import __version__, archive, planner, report, solver
from .archive import js, one

## Число байтов в гибибайте.
GIB = 1024**3


def usage(root):
    """Суммирует размеры файлов реестра, журнала WAL и разделяемой памяти в байтах.

    @param root Каталог реестра и отчётов.
    """
    total = 0
    for name in ("registry.sqlite", "registry.sqlite-wal", "registry.sqlite-shm"):
        try:
            total += (root / name).stat().st_size
        except FileNotFoundError:
            pass
    return total


def initialize(root):
    """Помечает оборванные сессии при запуске и возвращает последнюю запись.

    @param root Каталог реестра и отчётов.
    """
    with archive.writer(root) as db, db:
        if db.execute("PRAGMA quick_check").fetchone()[0] != "ok":
            raise ValueError("Повреждён реестр. Восстановите его из копии")
        for r in db.execute(
            "SELECT id FROM sessions WHERE status IN ('running','paused','stopping')"
        ).fetchall():
            db.execute(
                "UPDATE sessions SET status='interrupted',ended=?,message=? WHERE id=?",
                (report.now(), "Работа прервана. Сохранены все подтверждённые пакеты.", r["id"]),
            )
            report.summary(db, root, r["id"])
        return one(db, "SELECT * FROM sessions ORDER BY id DESC LIMIT 1")


class Controller:
    """Координирует рабочие потоки и сохраняет подтверждённые пакеты в одном реестре."""

    def __init__(self, root):
        """Инициализирует состояние управляющего потока для каталога исследования.

        @param root Каталог реестра и отчётов.
        """
        ## Каталог открытого реестра.
        self.root = Path(root).resolve()
        last = initialize(self.root)
        ## Защита полей, общих для координатора и управляющих команд.
        self.lock = threading.RLock()
        ## Событие для передачи команд ожидающему потоку.
        self.wake = threading.Event()
        ## Процесс, для которого измеряется потребление ресурсов.
        self.proc = psutil.Process()
        self.proc.cpu_percent()
        ## Управляющий поток активной сессии.
        self.thread = None
        ## Параметры текущего или последнего запуска.
        self.config = planner.DEFAULTS | json.loads(last["config"]) if last else planner.DEFAULTS.copy()
        ## Номер сессии в реестре.
        self.sid = last["id"] if last else None
        ## Состояние сессии.
        self.status = last["status"] if last else "idle"
        ## Время активной работы в секундах.
        self.elapsed = last["elapsed"] if last else 0
        ## Причина последнего изменения состояния.
        self.message = last["message"] if last else ""
        ## Список текущих заданий.
        self.active = []
        ## Число проверяемых кандидатов в секунду.
        self.speed = 0
        ## Запрос на синхронизацию журнала.
        self.saving = False
        ## Время последнего замера и загрузка процессора.
        self.samples = (0, 0.0)
        ## Момент остановки для запуска с ограничением по времени суток.
        self.deadline = (
            (datetime.fromisoformat(last["started"]).timestamp() + self.config["seconds"])
            if last and self.config["until"]
            else None
        )
        ## Запрос паузы после текущего пакета.
        self.pause = False
        ## Запрос на завершение без потери принятого пакета.
        self.stop = False

    def live(self):
        """Проверяет, работает ли управляющий поток."""
        return bool(self.thread and self.thread.is_alive())

    def start(self, options=None, resume=False):
        """Начинает расчёт или восстанавливает последнюю сессию.

        @param options Настройки запуска.
        @param resume Продолжить последнюю зарегистрированную сессию.
        @return Идентификатор сессии после инициализации координатора.
        """
        with self.lock:
            if self.live():
                raise ValueError("Уже есть активная сессия")
            cfg = planner.validate_config((self.config if resume else {}) | (options or {}), not resume)
            if resume and not self.sid:
                raise ValueError("Нет сохранённого запуска")
            if resume and planner.specification(cfg) != planner.specification(self.config):
                raise ValueError("Изменилась область поиска. Создайте новую сессию")
            if resume and cfg["mode"] != "continuous" and cfg["seconds"] <= self.elapsed:
                raise ValueError("Бюджет исчерпан. Запустите новую сессию с этими параметрами.")
            self.config = cfg
            if not resume:
                self.deadline = (
                    time.time() + cfg["seconds"] if cfg["until"] and cfg["mode"] != "continuous" else None
                )
            self.pause = self.stop = self.saving = False
            self.status = "running"
            self.message = ""
            self.wake.clear()
            if not resume:
                self.elapsed = 0
                self.sid = None
            ready = threading.Event()
            self.thread = threading.Thread(
                target=self._main, args=(resume, ready), name="gre-writer", daemon=False
            )
            self.thread.start()
        ready.wait()
        if self.status == "failed":
            raise RuntimeError(self.message)
        return self.sid

    def control(self, action, **kw):
        """Передаёт управляющее действие и параметры действующей сессии.

        @param action Запрошенное действие над сессией.
        @param kw Параметры изменения бюджета или настроек.
        """
        if action == "resume" and kw:
            raise ValueError("Возобновление не принимает изменения области")
        if action == "resume" and not self.live():
            return self.start(resume=True)
        with self.lock:
            if not self.live():
                raise ValueError("Нет активной сессии")
            if action == "pause":
                self.pause = True
                self.message = "Пауза после текущего пакета"
            elif action == "resume":
                self.pause = False
                self.message = ""
            elif action == "stop":
                self.status = "stopping"
                self.stop = True
            elif action == "save":
                self.saving = True
            elif action == "extend":
                extra = kw.get("seconds")
                if (
                    type(extra) not in (int, float)
                    or not 0 < extra <= 315360000
                    or self.config["mode"] == "continuous"
                ):
                    raise ValueError("Нужно задать положительную добавку к конечному бюджету")
                seconds = self.config["seconds"]
                if self.deadline:
                    seconds = self.elapsed + max(0, self.deadline - time.time())
                self.config = planner.validate_config(
                    dict(self.config, seconds=seconds + extra, until=""), False
                )
                self.deadline = None
            elif action == "update":
                if set(kw) - set(planner.EDITABLE):
                    raise ValueError("Недопустимый параметр управления")
                self.config = planner.validate_config(self.config | kw, False)
            else:
                raise ValueError("Неизвестная команда")
            self.wake.set()
        return self.sid

    def wait(self, timeout=None):
        """Ожидает завершения управляющего потока в пределах заданного времени.

        @param timeout Максимальное время ожидания в секундах.
        @return Состояние сессии на момент возврата.
        """
        if self.thread:
            self.thread.join(timeout)
        return self.status

    def close(self):
        """Запрашивает штатную остановку и дожидается завершения записи."""
        if self.live():
            try:
                self.control("stop")
            except ValueError:
                pass
            self.wait()

    def snapshot(self, *, results=None):
        """Читает итоги и, по запросу, страницу результатов в одной транзакции.

        Сводка и выборка из реестра относятся к одному снимку. Состояние потоков меняется независимо.

        @param results Тройка из фильтров, лимита строк и смещения либо None для одной сводки.
        """
        with self.lock:
            elapsed = self.elapsed
            cfg = self.config.copy()
            sid = self.sid
            ts, cpu = self.samples
            if time.monotonic() - ts > 0.2:
                cpu = self.proc.cpu_percent() / max(1, os.cpu_count() or 1)
                self.samples = (time.monotonic(), cpu)
            active = self.active[:]
            status = self.status
            message = self.message
            deadline, speed = self.deadline, self.speed
        extra = {}
        with closing(archive.connect(self.root)) as db:
            total = archive.totals(db)
            delta = archive.delta(db, sid)
            recent = [
                dict(x)
                for x in db.execute("""SELECT id,status,started,elapsed,report FROM sessions
                    ORDER BY id DESC LIMIT 15""")
            ]
            # Страница относится к той же ревизии, что и итоги, даже при параллельной записи.
            if results is not None:
                extra["results"] = archive.list_tasks(db, *results)
        return dict(
            status=status,
            session=sid,
            elapsed=elapsed,
            config=cfg,
            message=message,
            workers=len(active),
            remaining=None
            if cfg["mode"] == "continuous"
            else max(0, deadline - time.time() if deadline else cfg["seconds"] - elapsed),
            cpu=cpu,
            ram_gb=self.proc.memory_info().rss / GIB,
            disk_free_gb=shutil.disk_usage(self.root).free / GIB,
            storage_mb=usage(self.root) / 2**20,
            active=active,
            speed=speed,
            total=total,
            delta=delta,
            recent=recent,
            **extra,
        )

    def _main(self, resume, ready):
        """Управляет жизненным циклом сессии от регистрации до записи отчёта.

        @param resume Продолжить последнюю зарегистрированную сессию.
        @param ready Событие завершения инициализации.
        """
        try:
            with archive.writer(self.root) as db:
                with db:
                    if resume:
                        data = one(db, "SELECT * FROM sessions WHERE id=?", self.sid)
                        if (
                            not data
                            or planner.specification(self.config)
                            != planner.specification(planner.DEFAULTS | json.loads(data["config"]))
                            or not 0 <= data["cursor"] <= planner.Grid(self.config).size
                        ):
                            raise ValueError("Сохранённая область и курсор не совпадают с запросом")
                        planner.check_grid(db, self.sid, self.config, data["cursor"])
                        if data["version"] != __version__:
                            raise ValueError("Запуск требует предыдущей версии программы")
                        db.execute(
                            "UPDATE sessions SET status='running',ended=NULL,report=NULL WHERE id=?",
                            (self.sid,),
                        )
                        cursor = data["cursor"]
                        resources = json.loads(data["resources"])
                    else:
                        cursor = 0
                        resources = dict(
                            bytes_start=usage(self.root), peak_rss=0, work=0, rounds=0, cpu_seconds=0
                        )
                        self.sid = db.execute(
                            """INSERT INTO sessions(started,status,config,host,baseline,version,resources)
                            VALUES(?,?,?,?,?,?,?)""",
                            (
                                report.now(),
                                "running",
                                js(self.config),
                                js(report.host()),
                                js(archive.totals(db)),
                                __version__,
                                js(resources),
                            ),
                        ).lastrowid
                        planner.register_grid(db, self.sid, self.config)
                ready.set()
                try:
                    end, message = self._run(db, cursor, resources)
                except Exception as e:
                    traceback.print_exc()
                    end, message = "failed", str(e)
                self.active = []
                self.speed = 0
                resources.update(bytes_end=usage(self.root), free_disk=shutil.disk_usage(self.root).free)
                with db:
                    db.execute(
                        """UPDATE sessions SET status=?,ended=?,elapsed=?,message=?,config=?,resources=?
                                WHERE id=?""",
                        (
                            end,
                            report.now(),
                            self.elapsed,
                            message,
                            js(self.config),
                            js(resources),
                            self.sid,
                        ),
                    )
                    report.summary(db, self.root, self.sid)
                db.execute("PRAGMA wal_checkpoint(PASSIVE)")
                self.status = end
                self.message = message
        except Exception as e:
            self.status = "failed"
            self.message = str(e)
            traceback.print_exc()
        finally:
            ready.set()
            self.active = []
            self.speed = 0

    def _run(self, db, cursor, resources):
        """Выдаёт задачи рабочим потокам и публикует результаты на границах пакетов.

        @param db Соединение SQLite с реестром.
        @param cursor Номер следующей точки в сетке параметров.
        @param resources Данные о потреблении ресурсов сессии.
        """
        sid = self.sid
        grid = planner.Grid(self.config)
        base = self.elapsed
        start = last_save = last_speed = time.monotonic()
        old_work = resources["work"]
        cpu0 = sum(self.proc.cpu_times()[:2])
        prev_cpu = resources["cpu_seconds"]

        def sync():
            """Сохраняет положение в сетке задач и состояние сессии."""
            resources["cpu_seconds"] = prev_cpu + sum(self.proc.cpu_times()[:2]) - cpu0
            db.execute(
                "UPDATE sessions SET elapsed=?,status=?,config=?,resources=? WHERE id=?",
                (self.elapsed, self.status, js(self.config), js(resources), sid),
            )

        with ThreadPoolExecutor(max_workers=os.cpu_count() or 1, thread_name_prefix="gre") as pool:
            while True:
                now = time.monotonic()
                self.elapsed = base + (now - start)
                cfg = self.config
                self.wake.clear()
                if self.stop:
                    return "stopped", "Вычисления остановлены, пакеты сохранены"
                if self.saving or now - last_save >= cfg["checkpoint"]:
                    with db:
                        sync()
                    db.execute("PRAGMA wal_checkpoint(PASSIVE)")
                    if self.saving:
                        self.message = "Сохранено в " + report.now()
                    self.saving = False
                    last_save = now
                if self.deadline and time.time() >= self.deadline:
                    return "completed", "Наступило заданное время завершения"
                if self.pause:
                    self.status = "paused"
                    self.active = []
                    self.speed = 0
                    self.message = "Работа приостановлена"
                    with db:
                        sync()
                    self.wake.wait(0.25)
                    start += time.monotonic() - now
                    continue
                self.status = "running"
                remaining = cfg["seconds"] - self.elapsed if cfg["mode"] != "continuous" else float("inf")
                if self.deadline:
                    remaining = min(remaining, self.deadline - time.time())
                if remaining <= 0:
                    return (
                        "completed",
                        "Временной бюджет исчерпан. Поиск можно продолжить в следующей сессии.",
                    )
                rss = self.proc.memory_info().rss
                resources["peak_rss"] = max(resources["peak_rss"], rss)
                reason = ""
                free = shutil.disk_usage(self.root).free
                if rss >= cfg["ram_gb"] * GIB or psutil.virtual_memory().available < 128 * 2**20:
                    reason = "Достигнут предел памяти"
                if usage(self.root) - resources["bytes_start"] >= cfg["storage_gb"] * GIB:
                    reason = "Достигнут предел новых данных"
                if free <= cfg["min_free_gb"] * GIB + 2**20:
                    reason = "Достигнут резерв свободного места"
                if reason:
                    return "stopped", reason + ". Контрольная точка сохранена."
                slots = min(cfg["threads"], max(1, int((cfg["ram_gb"] * GIB - rss) / (16 * 2**20))))
                ms = max(1, int(min(cfg["slice_ms"], 1000 * remaining)))
                with db:
                    if cursor < grid.size and (resources["rounds"] % 4 == 0 or not resources["rounds"]):
                        cursor = grid.fill(db, sid, cursor, max(8, slots * 3))
                    jobs = planner.select(db, sid, cfg, ms, slots, rescue=resources["rounds"] % 12 == 11)
                    if not jobs and cursor < grid.size:
                        cursor = grid.fill(db, sid, cursor, max(8, slots * 3))
                        jobs = planner.select(
                            db, sid, cfg, ms, slots, rescue=resources["rounds"] % 12 == 11
                        )
                    jobs = solver.expand(db, jobs, slots)
                if not jobs:
                    if cursor < grid.size:
                        continue
                    field = "complete" if cfg["strategy"] == "catalog" else "proved"
                    if db.execute(
                        f"SELECT 1 FROM scope a JOIN tasks t ON a.task=t.id WHERE a.session=? AND NOT t.{field} LIMIT 1",
                        (sid,),
                    ).fetchone():
                        continue
                    return "completed", "Все выбранные цели достигнуты"
                # Верхняя оценка стоимости пакета с Python-объектами и восстановлением копий.
                allowance = min(cfg["ram_gb"] * GIB - rss, psutil.virtual_memory().available * 0.8)
                reserve = 0
                for index, j in enumerate(jobs):
                    t = j["t"]
                    size = t["n"] * t["w"]
                    added = t["n"] * (t["k"] - 2) // 2 + size * t["l"] // 2
                    packet = j["limit"] if j["key"] == "exact" else 1
                    need = (
                        2**20
                        + size * size * 2
                        + size * (t["k"] + t["l"]) * 140
                        + added * (260 + packet * 110)
                    )
                    if j["key"] in ("q_sat", "sat"):
                        need += 64 * 2**20
                    if reserve + need > allowance:
                        if index == 0:
                            return (
                                "stopped",
                                "Оценка памяти пакета превышает лимит. Уменьшите размер пакета или диапазон.",
                            )
                        jobs = jobs[:index]
                        break
                    reserve += need
                self.active = [
                    {
                        **{k: j["t"][k] for k in ("id", "n", "k", "w", "l", "stage", "lb", "ub")},
                        "method": j["key"],
                    }
                    for j in jobs
                ]
                futures = [pool.submit(solver.work, j) for j in jobs]
                outputs = [f.result() for f in futures]
                with db:
                    for job, out in zip(jobs, outputs):
                        solver.commit(db, sid, job, out)
                        resources["work"] += (
                            out["stats"].get("steps", 0)
                            + out["stats"].get("leaves", 0)
                            + int(job["key"] == "construct")
                        )
                    resources["rounds"] += 1
                    self.elapsed = base + time.monotonic() - start
                    sync()
                if time.monotonic() - last_speed > 0.4:
                    self.speed = (resources["work"] - old_work) / (time.monotonic() - last_speed)
                    last_speed = time.monotonic()
                    old_work = resources["work"]
                # Загрузка в процентах от выделенных потоков. Сон прерывается управляющей командой.
                wait = (time.monotonic() - now) * (100 / cfg["cpu"] - 1)
                if wait > 0.0001:
                    self.wake.wait(min(max(0, remaining - (time.monotonic() - now)), wait))
