"""Общий формат диагностики и формулы контрольных сумм расстояний."""

import ast
import json
import operator
from hashlib import sha256
from pathlib import Path

## Начало относительных путей в протоколе проверки.
ROOT = Path(__file__).resolve().parents[2]
## Проверяемые формулы и ограничение порядка графа.
CFG = json.loads(Path(__file__).with_name("policy.json").read_text(encoding="utf-8"))
## Допустимые арифметические операции в контрольных формулах.
OPS = {ast.Mult: operator.mul, ast.Div: operator.truediv, ast.Add: operator.add, ast.Sub: operator.sub}


def calc(name, **values):
    """Вычисляет выражение из списка контрольных формул над заданными числами.

    @param name Имя формулы.
    @param values Значения переменных формулы.
    """

    def visit(node):
        """Разрешает только имена, числовые константы и четыре арифметические операции."""
        if isinstance(node, ast.Name):
            return values[node.id]
        if isinstance(node, ast.Constant) and type(node.value) in (float, int):
            return node.value
        if isinstance(node, ast.BinOp) and type(node.op) in OPS:
            return OPS[type(node.op)](visit(node.left), visit(node.right))
        raise ValueError("Недопустимая формула")

    return visit(ast.parse(CFG["formulas"][name], mode="eval").body)


def dump(obj):
    """Приводит объект к детерминированному представлению JSON для сравнения полей.

    @param obj Сериализуемая запись.
    """
    return json.dumps(obj, ensure_ascii=False, sort_keys=True, indent=2, allow_nan=False)


def fingerprint(obj):
    """Вычисляет контрольную сумму нормализованной записи.

    @param obj Сериализуемая запись.
    """
    return sha256(dump(obj).encode()).hexdigest()


def issue(code, where, reason, evidence, fix, severity="critical"):
    """Формирует сообщение об ошибке с местом нарушения и способом проверки.

    @param code Код нарушения.
    @param where Место нарушения во входных данных.
    @param reason Причина отклонения.
    @param evidence Фактическое значение или причина расхождения.
    @param fix Способ проверки или исправления.
    @param severity Уровень ошибки.
    """
    return dict(
        code=code,
        location=str(where),
        reason=reason,
        evidence=str(evidence),
        fix=fix,
        severity=severity,
    )
