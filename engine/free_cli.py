"""Команды поиска минимума при свободном выборе основания, без архива."""

import argparse
import json
import math

from .free_model import Spec

COMMANDS = {
    "wheel": ("nk", "колеса"),
    "cylinder": ("nkwl", "цилиндра"),
    "block": ("nkwlcm", "блока цилиндров"),
    "study": ("nkwlcm", "трёх этапов"),
}


def _seconds(text: str) -> float:
    value = float(text)
    if not math.isfinite(value) or value < 0:
        raise argparse.ArgumentTypeError("нужно конечное неотрицательное число секунд")
    return value


def register(commands):
    """На каждом этапе разрешены только его собственные параметры."""
    for command, (keys, title) in COMMANDS.items():
        positional = " ".join(keys.upper())
        named = " ".join(f"--{key} {key.upper()}" for key in keys)
        help_text = f"Минимальный диаметр {title} при свободном выборе графа"
        if command == "study":
            help_text = "Три свободных минимума и проверка их совместимости"
        parser = commands.add_parser(
            command,
            allow_abbrev=False,
            help=help_text,
            description=help_text + ". Все параметры укажите по порядку либо все по именам.",
            usage=f"%(prog)s ({positional} | {named}) [--seconds S] [--json] [--edges]"
            + (" [--sequential]" if command == "study" else ""),
            epilog="Код завершения 0 при доказанном минимуме и 3, если известны только границы.",
        )
        parser.set_defaults(free_parser=parser)
        if command == "study":
            parser.add_argument(
                "--sequential",
                action="store_true",
                help="Сравнить с последовательным выбором по всем оптимальным основаниям",
            )
        parser.add_argument("values", nargs="*", type=int, metavar="X", help=positional)
        for key in keys:
            parser.add_argument("--" + key, action="append", type=int, metavar=key.upper())
        parser.add_argument(
            "--seconds",
            metavar="S",
            type=_seconds,
            default=5.0 if command == "study" else None,
            help=(
                "Бюджет на поиск каждого этапа в секундах (по умолчанию 5)."
                if command == "study"
                else "Время поиска в секундах, без ограничения по умолчанию."
            )
            + " При 0 только оценки без выдачи рёбер.",
        )
        parser.add_argument("--json", action="store_true", help="Вывести результат в JSON")
        parser.add_argument(
            "--edges", action="store_true", help="Запросить рёбра графа для верхней границы в JSON."
        )


def _spec(args: argparse.Namespace) -> Spec:
    keys, _ = COMMANDS[args.command]
    named = [getattr(args, key) for key in keys]
    if args.values:
        if any(named):
            raise ValueError("Нельзя смешивать позиционные и именованные параметры")
        if len(args.values) != len(keys):
            raise ValueError("Нужны параметры " + " ".join(keys.upper()))
        values = args.values
    else:
        if any(not items or len(items) != 1 for items in named):
            raise ValueError("Задайте каждый именованный параметр ровно один раз")
        values = [items[0] for items in named]
    params = dict(zip(keys, values, strict=True))
    if "w" in params and params["w"] < 2:
        raise ValueError("Для цилиндра требуется W ≥ 2")
    if "c" in params and params["c"] < 2:
        raise ValueError("Для блока требуется C ≥ 2")
    return Spec(**params)


_JOINT = {
    "proved": "Совместное достижение трёх минимумов доказано.",
    "unknown": "Совместное достижение трёх минимумов не установлено.",
    "impossible": "Совместное достижение трёх минимумов исключено.",
}


def _show(p, result):
    keys, title = list(COMMANDS.values())[p.stage - 1]
    params = ", ".join(f"{key.upper()}={getattr(p, key)}" for key in keys)
    print(f"{params}   ·   вершин {p.size}, рёбер {result['edge_count']}")
    if result["proved"]:
        print(f"Минимальный диаметр {title} равен {result['minimum']}.")
    else:
        print(f"Минимальный диаметр {title} пока не установлен.")
    if result["proved"] and result["lower_reason"] == result["upper_reason"]:
        reason = result["lower_reason"]
        if reason.startswith("Малое колесо, конструкции"):
            reason = "Колесо неполно, и существует конструкция с диаметром два"
        print(f"Обе границы равны {result['lb']}. {reason.rstrip('.')}.")
    else:
        print(f"Нижняя граница {result['lb']} — {result['lower_reason']}")
        print(f"Верхняя граница {result['ub']} — {result['upper_reason']}")
    search = "выполнялась" if result["threshold_search"] else "не выполнялась"
    print(f"{result['method']}. Проверка порогов {search}. Время {result['elapsed_seconds']:.6f} с.")
    print("НИР v13 · " + " · ".join(result["references"]))
    if result["basis_diameters"]:
        ds = ", ".join(map(str, result["basis_diameters"]))
        print(f"Структура и расстояния проверены. Диаметры вложенных графов ({ds}).")
    elif result["verification"] == "no_witness":
        print("Рёбра не получены. Независимая проверка графа не проводилась.")
    else:
        print("Проверка рёбер не запрашивалась.")
    if result.get("stop"):
        print(result["stop"])


def run(args: argparse.Namespace) -> None:
    """Вывести точный ответ либо интервал, если поиск не закончен."""
    try:
        p = _spec(args)
    except ValueError as exc:
        args.free_parser.error(str(exc))

    from .free_study import prefixes, solve, study

    combined = args.command == "study"
    if combined:
        result = study(p, seconds=args.seconds, edges=args.edges, sequential=args.sequential)
        records = result["stages"] + result.get("sequential", [])
    else:
        result = solve(p, args.seconds, args.edges)
        records = [result]
    if args.json or args.edges:
        print(json.dumps(result, ensure_ascii=False))
    elif not combined:
        _show(p, result)
    else:
        for spec, row in zip(prefixes(p), result["stages"], strict=True):
            _show(spec, row)
            print()
        if args.sequential:
            print("Последовательный выбор по всем оптимальным основаниям")
            for row in result["sequential"]:
                value = row["minimum"] if row["proved"] else f"[{row['lb']}, {row['ub']}]"
                count = row["checked"]
                detail = f" · дополнительно проверено графов {count}" if count else ""
                print(f"Этап {row['stage']} · {value} · {row['method']}{detail}")
                if row.get("stop"):
                    print(row["stop"])
        print(_JOINT[result["joint"]])
    if not all(row["proved"] for row in records):
        raise SystemExit(3)
