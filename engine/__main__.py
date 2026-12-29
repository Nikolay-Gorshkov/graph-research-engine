"""Консольный запуск и обслуживание архива."""

import argparse
import json
import signal
import sys
import time
from contextlib import closing
from pathlib import Path

from . import __version__, free_cli


def output(data):
    """Выводит результат команды в JSON и сразу освобождает буфер вывода.

    @param data Объект для вывода в стандартный поток.
    """
    print(json.dumps(data, ensure_ascii=False, indent=2), flush=True)


def parse():
    """Разбирает подкоманду и её параметры. Общий каталог задаётся перед именем команды."""
    cli = argparse.ArgumentParser(prog="gre", description="Минимизация диаметра колёс, цилиндров и блоков")
    cli.add_argument(
        "--root",
        type=Path,
        default=Path(__file__).resolve().parents[1] / "data",
        help="Отдельный каталог реестра, состояний и отчётов",
    )
    cli.add_argument("--version", action="version", version=__version__)
    commands = cli.add_subparsers(dest="command", required=True)
    free_cli.register(commands)
    # При явной свободной команде не нужны настройки сессии и её
    # зависимости. Остальные формы, в том числе общая справка и неполные
    # опции, разбираются полным парсером. Аргументы проверяет argparse.
    args = sys.argv[1:]
    if args and args[0] == "--root":
        args = args[2:]
    elif args and args[0].startswith("--root="):
        args = args[1:]
    if args and args[0] in free_cli.COMMANDS:
        return cli.parse_args()

    from . import planner

    r = commands.add_parser("run", help="Вычислительная сессия")
    r.add_argument("--config", type=Path, help="Настройки JSON")
    for key, value in planner.DEFAULTS.items():
        name = "--" + key.replace("_", "-")
        if type(value) is bool:
            r.add_argument(name, action=argparse.BooleanOptionalAction, default=None)
        else:
            r.add_argument(
                name,
                type=float
                if key in ("cpu", "seconds", "ram_gb", "storage_gb", "min_free_gb", "checkpoint", "refresh")
                else type(value),
                help=f"Стандартное значение {value}",
            )
    commands.add_parser("resume", help="Продолжение последней сессии")
    commands.add_parser("status", help="Состояние реестра")
    s = commands.add_parser("list", help="Задачи и границы")
    for key in ("n", "k", "w", "l", "stage", "kind", "ref", "id", "parent", "proof"):
        s.add_argument("--" + key)
    s.add_argument("--limit", type=int, default=50)
    s.add_argument("--offset", type=int, default=0)
    s.add_argument("--all", action="store_true")
    for cmd in ("graph", "export", "verify"):
        c = commands.add_parser(
            cmd,
            help={
                "graph": "Показать представителя",
                "export": "Выгрузить таблицу или граф",
                "verify": "Проверить реестр",
            }[cmd],
        )
        c.add_argument("--id", type=int, required=cmd == "graph")
        c.add_argument("--index", type=int, default=0)
        if cmd in ("graph", "export"):
            c.add_argument("--class-key", help="Проверить идентичность выбранного представителя")
        if cmd == "verify":
            c.add_argument(
                "--replay",
                action="store_true",
                help="Дополнительно повторить малые DFS без контрольных точек",
            )
        if cmd == "graph":
            c.add_argument("--advanced", action="store_true")
        if cmd == "export":
            c.add_argument("file", type=Path)
            c.add_argument(
                "--format", choices=("csv", "parquet", "graph6", "sparse6", "json"), required=True
            )
    c = commands.add_parser("import", help="Верификация и добавление представителя")
    c.add_argument("file", type=Path)
    c.add_argument("--format", choices=("graph6", "sparse6", "json"), required=True)
    commands.add_parser("analyze", help="Сводка по таблице Parquet").add_argument("file", type=Path)
    c = commands.add_parser("map", help="Сгруппировать задачи P и Q из Parquet в JSON")
    c.add_argument("file", type=Path)
    c.add_argument("output", type=Path)
    commands.add_parser("migrate", help="Проверка v1 без записи либо перенос в новый каталог").add_argument(
        "--dest", type=Path
    )
    commands.add_parser("backup", help="Сохранить копию реестра").add_argument("dest", type=Path)
    commands.add_parser("rules", help="Реестр правил")
    c = commands.add_parser(
        "construct", help="Построить и проверить один цилиндр без записи в базу, NW≤4096"
    )
    for key in "nkwl":
        c.add_argument(key, type=int)
    c.add_argument("--edges", action="store_true", help="Добавить хорды и внешние рёбра в JSON")
    base = c.add_mutually_exclusive_group()
    base.add_argument(
        "--bipartite", action="store_true", help="Зафиксировать H=K_{K,K} при N=2K и решить R"
    )
    base.add_argument(
        "--free-base",
        action="store_true",
        help="Минимизировать диаметр цилиндра без требования оптимальности H",
    )
    c = commands.add_parser("rings", help="Точные минимумы по трём семействам кубических графов")
    c.add_argument("n", type=int, help="Чётный порядок от шести")
    c.add_argument("--chords", choices=("cr", "haar", "htg"), help="Вывести также хорды одного колеса")
    c.add_argument(
        "--mean", action="store_true", help="Среди лучших CR минимизировать также среднее расстояние"
    )
    c.add_argument(
        "--unique", action="store_true", help="По одному набору параметров HTG на класс изоморфизма"
    )
    c = commands.add_parser("polyhex", help="Профиль расстояний H(p,q,t) в нумерации Zhang, Xu, Yang")
    for key in ("p", "q", "t"):
        c.add_argument(key, type=int)
    c.add_argument("--sphere", type=int, help="Дополнительно вывести размер сферы и шара заданного радиуса")
    c = commands.add_parser("htg", help="Диаметр сотового тора и кратчайший маршрут")
    c.add_argument("columns", type=int, help="Число столбцов")
    c.add_argument("rows", type=int, help="Чётное число строк")
    c.add_argument("jump", type=int, help="Сдвиг при переходе из последнего столбца в первый")
    c.add_argument(
        "--profile", action="store_true", help="Суммы, среднее и сжатое распределение расстояний"
    )
    c.add_argument("--sphere", type=int, help="Размер сферы и шара заданного радиуса")
    c.add_argument(
        "--route",
        nargs=4,
        type=int,
        metavar=("I", "J", "U", "V"),
        help="Кратчайший путь из (I,J) в (U,V), нумерация с нуля",
    )
    c = commands.add_parser("voltage", help="Циклический поиск переходов при L=2 и NW≤128")
    c.add_argument("n", type=int)
    c.add_argument("k", type=int)
    c.add_argument("w", type=int)
    c.add_argument("--target", type=int, choices=(2, 3), default=3)
    c.add_argument("--steps", type=int, default=100000)
    c.add_argument("--seed", type=int, default=2026)
    c.add_argument("--fixed", help="Хорды фиксированного основания в том же формате, что у sat")
    c = commands.add_parser("sat", help="Поиск контрпримера для порога")
    for key, default in dict(n=None, k=None, w=1, l=0, cap=2, target=2, ms=1000, conflicts=20000).items():
        c.add_argument("--" + key, type=int, required=default is None, default=default)
    c.add_argument("--fixed")
    c.add_argument("--save", type=Path)
    commands.add_parser("replay", help="Перепроверка SAT").add_argument("file", type=Path)
    c = commands.add_parser("implicit", help="Доступ к неявному каталогу K=N−1 W=2 L=1")
    c.add_argument("n", type=int)
    c.add_argument("--start", type=int, default=0)
    c.add_argument("--l", type=int, default=1)
    c.add_argument("--count", type=int, default=1)
    c.add_argument("--rank", type=Path, help="JSON представителя для вычисления номера")
    return cli.parse_args()


def run(args):
    """Запускает сессию и дожидается сохранения текущего пакета при прерывании.

    @param args Разобранные аргументы командной строки.
    """
    from . import planner
    from .control import Controller

    control = Controller(args.root)
    interrupted = False

    def request_stop(*_):
        """Передаёт запрос на остановку основному циклу ожидания."""
        # На CPython 3.12 исключение внутри join может скрыть ещё работающий поток.
        nonlocal interrupted
        interrupted = True

    previous = {sig: signal.signal(sig, request_stop) for sig in (signal.SIGINT, signal.SIGTERM)}
    try:
        if args.command == "resume":
            control.start(resume=True)
        else:
            cfg = json.loads(args.config.read_text()) if args.config else {}
            cfg.update({k: v for k, v in vars(args).items() if k in planner.DEFAULTS and v is not None})
            control.start(cfg)
        print(f"Сессия №{control.sid} · {args.root.resolve()}", flush=True)
        while control.live():
            deadline = time.monotonic() + max(0.25, control.config["refresh"])
            while control.live() and not interrupted and (delay := deadline - time.monotonic()) > 0:
                control.wait(min(0.05, delay))
            if interrupted:
                print("Сохранение текущего пакета…")
                break
            if control.live():
                s = control.snapshot()
                print(
                    f"{s['elapsed']:.1f} с · {s['speed']:.0f} кандидатов/с · доказано {s['total']['proved']} из {s['total']['tasks']}",
                    flush=True,
                )
    finally:
        try:
            control.close()
        finally:
            for sig, handler in previous.items():
                signal.signal(sig, handler)
    if control.status == "failed":
        raise RuntimeError(control.message)
    s = control.snapshot()
    output(
        dict(
            status=s["status"],
            message=s["message"],
            elapsed=s["elapsed"],
            delta=s["delta"],
            report=str(args.root.resolve() / "reports" / f"{control.sid}.md"),
        )
    )


def main():
    """Выполняет команду и закрывает соединение с реестром после чтения."""
    a = parse()
    cmd = a.command
    if cmd in free_cli.COMMANDS:
        return free_cli.run(a)
    if cmd in ("run", "resume"):
        return run(a)
    from . import archive, codec, planner, report, verify

    if cmd == "construct":
        from . import solver

        return output(
            solver.construct(
                a.n,
                a.k,
                a.w,
                a.l,
                include_edges=a.edges,
                fixed_bipartite=a.bipartite,
                free_base=a.free_base,
            )
        )
    if cmd in ("rings", "htg", "polyhex"):
        from research import ring_gap

        if cmd in ("htg", "polyhex"):
            if cmd == "polyhex":
                params = a.p, a.q, a.t
                profile = ring_gap.polyhex_profile(*params)
            else:
                params = a.columns, a.rows, a.jump
                profile = ring_gap.htg_profile(*params)
            result = {cmd: params, "diameter": profile.diameter}
            if cmd == "polyhex" or a.profile:
                result.update(
                    order=profile.order,
                    transmission=profile.transmission(),
                    wiener=profile.wiener(),
                    mean_distance=str(profile.mean_distance()),
                    distance_runs=profile.distance_runs(),
                )
            if a.sphere is not None:
                if a.sphere < 0:
                    raise ValueError("Радиус не может быть отрицательным")
                result.update(radius=a.sphere, sphere=profile.sphere(a.sphere), ball=profile.ball(a.sphere))
            if cmd == "htg" and a.route:
                distance, blocks = ring_gap.htg_route(*params, tuple(a.route[:2]), tuple(a.route[2:]))
                result.update(distance=distance, blocks=blocks)
            return output(result)
        cr, steps = ring_gap.all_minima(a.n)
        haar, shifts = ring_gap.haar_minima(a.n)
        htg, parameters = ring_gap.htg_minima(a.n, up_to_isomorphism=a.unique)
        result = dict(
            n=a.n,
            cr=dict(diameter=cr, steps=steps),
            haar=dict(diameter=haar, affine_classes=shifts),
            htg=dict(diameter=htg, parameters=parameters),
        )
        if a.mean:
            _, mean, steps = ring_gap.minimum_with_mean(a.n)
            result["cr"].update(mean_distance=str(mean), mean_steps=steps)
        if a.chords == "cr":
            result["chords"] = codec.pairs((i, (i + steps[0]) % a.n) for i in range(0, a.n, 2))
        elif a.chords:
            witness = ring_gap.optimal_wheel(a.n, cyclic=a.chords == "haar")
            result["chords"] = witness[2] if witness else None
        return output(result)
    if cmd == "voltage":
        from . import voltage

        h = planner.fixed_edges(a.fixed) if a.fixed else None
        return output(voltage.search(a.n, a.k, a.w, a.target, a.steps, a.seed, h))
    if cmd == "rules":
        from .rules import RULES

        return output(RULES)
    if cmd == "implicit":
        if not 4 <= a.n <= 512 or not 0 <= a.count <= 10000:
            raise ValueError("N от 4 до 512 и до 10000 объектов за запрос")
        total = codec.implicit_count(a.n)
        if a.rank:
            data = json.loads(a.rank.read_text())
            return output(dict(index=str(codec.virtual_rank(a.n, a.l, data["external"])), count=str(total)))
        if not 0 <= a.start < total:
            raise ValueError("Номер вне каталога")
        for i in range(a.start, min(total, a.start + a.count)):
            print(archive.js(dict(index=str(i), count=str(total), external=codec.virtual_at(a.n, a.l, i))))
        return
    if cmd in ("sat", "replay"):
        from . import sat

        if cmd == "replay":
            return output(sat.replay(a.file.read_bytes()))
        h = planner.fixed_edges(a.fixed) if a.fixed else None
        r = sat.solve(a.n, a.k, a.w, a.l, h, a.cap, a.target, a.ms, a.conflicts)
        evidence = r.pop("artifact")
        if evidence:
            r["verified"] = sat.replay(evidence)["verified"]
            if a.save:
                report.atomic(a.save, evidence)
        return output(r)
    if cmd == "migrate":
        from .migration import migrate

        return output(migrate(a.root, a.dest))
    if cmd == "backup":
        from .audit import backup

        return print(backup(a.root, a.dest))
    if cmd == "import":
        from . import audit, export

        return output(dict(id=audit.ingest(a.root, export.read(a.file.read_bytes(), a.format))))
    if cmd == "map":
        from .analysis import export_map

        export_map(a.file, a.output)
        return print(a.output)
    if cmd == "analyze":
        from . import export

        return output(export.analyze(a.file))
    with closing(archive.connect(a.root)) as db:
        if cmd == "status":
            return output(
                dict(
                    total=archive.totals(db),
                    latest=archive.one(
                        db,
                        "SELECT id,status,started,elapsed,report,message FROM sessions ORDER BY id DESC LIMIT 1",
                    ),
                )
            )
        if cmd == "list":
            return output(archive.list_tasks(db, vars(a), a.limit, a.offset))
        if cmd == "verify":
            from .audit import audit

            return output(audit(db, a.id, replay=a.replay))
        if cmd == "graph":
            record = archive.graph(db, a.id, a.index, class_key=a.class_key)
            if a.advanced:
                from . import _native

                record["stats"] = verify.verify_record(record, True)
                info = _native.symmetry_info(
                    record["n"], record["w"], record["chords" if record["w"] == 1 else "external"]
                )
                record["stats"].update(orbit=info["orbit"], stabilizer=info["stabilizer"])
            return output(record)
        if cmd == "export":
            from . import export

            if a.format in ("csv", "parquet"):
                data = export.table(db, a.format)
            elif a.id:
                data = export.encode(archive.graph(db, a.id, a.index, class_key=a.class_key), a.format)
            else:
                raise ValueError("Для представителя укажите --id")
            report.atomic(a.file, data)
            return print(a.file)


if __name__ == "__main__":
    try:
        main()
    except Exception as error:
        raise SystemExit(f"Ошибка запуска. {error}") from None
