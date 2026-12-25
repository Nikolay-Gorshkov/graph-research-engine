"""Общий формат диагностики и формулы контрольных сумм расстояний."""

import ast
import json
import operator
from hashlib import sha256
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
CFG = json.loads(Path(__file__).with_name("policy.json").read_text(encoding="utf-8"))
OPS = {ast.Mult: operator.mul, ast.Div: operator.truediv, ast.Add: operator.add, ast.Sub: operator.sub}


def calc(name, **values):
    """Вычисляет арифметическое выражение с заданными именованными параметрами."""

    def visit(node):
        if isinstance(node, ast.Name):
            return values[node.id]
        if isinstance(node, ast.Constant) and type(node.value) in (float, int):
            return node.value
        if isinstance(node, ast.BinOp) and type(node.op) in OPS:
            return OPS[type(node.op)](visit(node.left), visit(node.right))
        raise ValueError("Недопустимая формула")

    return visit(ast.parse(CFG["formulas"][name], mode="eval").body)


def dump(obj):
    return json.dumps(obj, ensure_ascii=False, sort_keys=True, indent=2, allow_nan=False)


def fingerprint(obj):
    return sha256(dump(obj).encode()).hexdigest()


def issue(code, where, reason, evidence, fix, severity="critical"):
    return dict(
        code=code,
        location=str(where),
        reason=reason,
        evidence=str(evidence),
        fix=fix,
        severity=severity,
    )
