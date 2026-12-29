"""Команды поиска минимума при свободном выборе основания, без архива."""

import argparse
import json
import math

from .free_model import Spec

COMMANDS = {
    "wheel": ("nk", "колеса"),
    "cylinder": ("nkwl", "цилиндра"),
    "block": ("nkwlcm", "блока цилиндров"),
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
        parser = commands.add_parser(
            command,
            allow_abbrev=False,
            help=help_text,
            description=help_text + ". Все параметры укажите по порядку либо все по именам.",
            usage=f"%(prog)s ({positional} | {named}) [--seconds S] [--json] [--edges]",
            epilog="Код завершения 0 при доказанном минимуме и 3, если известны только границы.",
        )
        parser.set_defaults(free_parser=parser)
        parser.add_argument("values", nargs="*", type=int, metavar="X", help=positional)
        for key in keys:
            parser.add_argument("--" + key, action="append", type=int, metavar=key.upper())
        parser.add_argument(
            "--seconds",
            metavar="S",
            type=_seconds,
            help="Время поиска в секундах, без ограничения по умолчанию. При 0 вычислить только границы.",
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


def run(args: argparse.Namespace) -> None:
    """Вывести точный ответ либо интервал, если поиск не закончен."""
    try:
        p = _spec(args)
    except ValueError as exc:
        args.free_parser.error(str(exc))

    from .free_minimum import minimize

    result = minimize(p, seconds=args.seconds, edges=args.edges)
    if args.json or args.edges:
        print(json.dumps(result, ensure_ascii=False))
    else:
        _, title = COMMANDS[args.command]
        if result["proved"]:
            print(f"Минимальный диаметр {title} равен {result['minimum']}.")
        else:
            print(f"Минимальный диаметр {title} пока не установлен.")
        if result["proved"] and result["lower_reason"] == result["upper_reason"]:
            print(result["lower_reason"])
        else:
            print(f"Нижняя граница {result['lb']} — {result['lower_reason']}")
            print(f"Верхняя граница {result['ub']} — {result['upper_reason']}")
        if result.get("stop"):
            print(result["stop"])
    if not result["proved"]:
        raise SystemExit(3)
