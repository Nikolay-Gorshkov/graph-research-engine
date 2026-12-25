"""Сверка графа из JSON с заданными параметрами, основанием и расстояниями."""

import json
from hashlib import sha256
from pathlib import Path

from .common import ROOT, fingerprint, issue
from .structure import check_graph, edge_set


def unique(fields):
    """Проверяет уникальность имён полей при чтении JSON.

    @param fields Пары имён и значений из декодера JSON.
    """
    obj = dict(fields)
    if len(obj) != len(fields):
        raise ValueError("В JSON повторяется имя поля")
    return obj


def reject(value):
    """Отклоняет нечисловые константы, которые стандартный декодер Python допускает в JSON.

    @param value Встреченное в JSON обозначение константы.
    """
    raise ValueError(f"Недопустимое значение {value}")


def require(cond, reason):
    """Прерывает разбор при нарушении условий входного формата.

    @param cond Проверяемое условие.
    @param reason Причина отклонения.
    """
    if not cond:
        raise ValueError(reason)


def audit(path: Path):
    """Проверяет один граф с необязательным описанием исходного колеса или цилиндра.

    Без списка родительских рёбер проверяется совпадение копий между собой.
    Проверка отдельного графа не устанавливает минимальность его диаметра.

    @param path Путь к файлу.
    """
    path = Path(path).expanduser().absolute()
    name = str(path.relative_to(ROOT) if path.is_relative_to(ROOT) else path)
    issues = []
    out = dict(
        inputs=[],
        sha256=None,
        format=None,
        stage=None,
        parameters=None,
        scope="Проверка не завершена.",
        parent_checked=False,
        issues=issues,
        result=None,
    )
    pointer = ""

    def problem(code, field, reason, evidence, fix, severity="critical"):
        """Добавляет диагностику с указателем на поле проверяемого графа."""
        issues.append(issue(code, name + "#" + field, reason, evidence, fix, severity))

    def compare(obj, key, value, prefix):
        """Сверяет переданное значение поля с результатом независимого пересчёта."""
        if key in obj and fingerprint(obj[key]) != fingerprint(value):
            problem(
                "graph_field",
                prefix + "/" + key,
                "Поле расходится с параметрами или проверкой.",
                f"В файле {str(obj[key])[:150]}, ожидается {str(value)[:150]}",
                "Сверить исходный протокол, нумерацию и пересчитанную оценку.",
            )

    try:
        require(path.is_file(), "Файл не найден")
        raw = path.read_bytes()
        out.update(inputs=[name], sha256=sha256(raw).hexdigest())
        record = json.loads(raw.decode("utf-8-sig"), object_pairs_hook=unique, parse_constant=reject)
        require(isinstance(record, dict), "Ожидается один JSON-объект графа")
        wrapped = "result" in record
        require(not ("task" in record and "parameters" in record), "Два набора параметров")
        require(
            wrapped or not {"task", "parameters"}.intersection(record),
            "Отсутствует result",
        )
        field = "task" if "task" in record else "parameters"
        src = record[field] if wrapped else record
        r = record["result"] if wrapped else record
        base = "/result" if wrapped else ""
        require(
            isinstance(src, dict) and isinstance(r, dict),
            "Нужны объекты параметров и результата",
        )
        require(not wrapped or "edges" not in record, "Неоднозначны edges и result.edges")
        pointer = "/" + field if wrapped else ""
        params = {key: src[key] for key in "NKWLCM" if key in src}
        require(
            {"N", "K"} <= params.keys() and all(type(x) is int for x in params.values()),
            "Нужны целые N, K и параметры этапа",
        )
        n = params["N"]
        w = params.get("W", 1)
        c = params.get("C", 1)
        stage = 3 if c > 1 else 2 if w > 1 else 1
        require(
            not wrapped or (field == "parameters" and stage == 3 or field == "task" and stage == 2),
            "Этап не совпадает со схемой вложенного результата",
        )
        out.update(
            stage="I" * stage,
            format=field + "/result" if wrapped else "flat",
            parameters=params,
        )
        if "stage" in record and record["stage"] != "I" * stage:
            compare(record, "stage", stage, "")
        if wrapped:
            for key in "NKWLCM":
                default = 1 if key in "WC" else 0
                for obj, pref in ((r, base), (record, "")):
                    compare(obj, key, params.get(key, default), pref)
            if field == "task":
                for key, origin in (
                    ("task_id", "id"),
                    ("parent_id", "parent_id"),
                    ("seed", "seed"),
                ):
                    if origin in src:
                        compare(r, key, src[origin], base)
        key = "parent_cylinder" if stage == 3 else "parent"
        keys = [k for k in ("parent", "parent_edges", "parent_cylinder") if k in record]
        require(
            len(keys) <= 1 and not (stage == 1 and keys),
            "Неоднозначный родитель или лишнее поле этапа I",
        )
        parent = None
        if keys:
            key = keys[0]
            pointer = "/" + key
            require(
                key != "parent_cylinder" or stage == 3,
                "Цилиндр может быть родителем только на этапе III",
            )
            ref = record[key]
            if isinstance(ref, list):
                ref = {"edges": ref}
            require(
                isinstance(ref, dict) and isinstance(ref.get("edges"), list),
                "Нужен список рёбер родителя",
            )
            parent = ref["edges"]
            p_params = {k: params[k] for k in ("NKWL" if stage == 3 else "NK")}
            for k in "NKWLCM":
                compare(ref, k, p_params.get(k, 1 if k in "WC" else 0), pointer)
            if wrapped and field == "task" and "id" in ref:
                compare(src, "parent_id", ref["id"], "/task")
                compare(r, "parent_id", ref["id"], base)
            checked = check_graph(p_params, parent)
            compare(ref, "score", checked["score"], pointer)
            compare(ref, "diameter", checked["score"][0], pointer)
        elif stage > 1:
            problem(
                "parent_missing",
                "/" + key,
                "Исходный родитель не передан.",
                "Можно сравнить только размеченные копии внутри этого графа.",
                "Передать точные рёбра зафиксированного родителя в parent_edges или штатном объекте.",
                "warning",
            )
        pointer = base + "/edges"
        require(isinstance(r.get("edges"), list), "Требуется полный список рёбер графа")
        result = check_graph(params, r["edges"], parent=parent)
        out["parent_checked"] = parent is not None
        desc = (
            "Спицевое колесо с выделенным циклом."
            if stage == 1
            else "Копии сверены с переданным размеченным родителем."
            if parent is not None
            else "Проверено только внутреннее соответствие копий. Родитель не передан."
        )
        out["scope"] = (
            desc
            + " Структура и оценка BFS. Оптимальность, происхождение и обоснование заявленной нижней границы не проверялись."
        )
        d = result["score"][0]
        for obj, pref in [(r, base), (record, "")] if wrapped else [(r, base)]:
            for k, value in (
                ("score", result["score"]),
                ("diameter", d),
                ("upper_bound", d),
                ("order", result["order"]),
                ("degree", result["degree"]),
            ):
                compare(obj, k, value, pref)
        if "F3" in r:
            pointer = base + "/F3"
            require(
                stage == 3 and isinstance(r["F3"], list),
                "F3 — список межцилиндровых рёбер этапа III",
            )
            size = n * w
            cross = {(a, b) for a, b in edge_set(r["edges"], result["order"]) if a // size != b // size}
            supplied = edge_set(r["F3"], result["order"])
            if cross != supplied:
                problem(
                    "intercopy_edges",
                    pointer,
                    "F3 расходится с полным графом.",
                    f"Пример расхождения {min(cross ^ supplied)}",
                    "Сверить список рёбер между копиями цилиндра.",
                )
        pointer = base + "/lower_bound"
        lb = r.get("lower_bound")
        if "lower_bound" in r:
            require(
                type(lb) is int and result["moore"] <= lb <= d,
                f"Заявлено {lb}, требуется {result['moore']} ≤ LB ≤ {d}",
            )
        if "proven" in r:
            require(type(r["proven"]) is bool, "proven должно быть логическим значением")
        if r.get("proven") or r.get("diameter_status") == "EXACT":
            require(
                lb == d,
                f"Статус доказанного минимума требует совпадения границ, LB={lb}, D={d}",
            )
        if "diameter_status" in r:
            require(
                r["diameter_status"] in ("EXACT", "UNKNOWN"),
                "Неизвестный статус диаметра",
            )
        if "diameter_two_status" in r:
            compare(
                r,
                "diameter_two_status",
                "FEASIBLE" if d <= 2 else "EXCLUDED" if lb and lb > 2 else "UNKNOWN",
                base,
            )
        if not any(x["severity"] == "critical" for x in issues):
            out["result"] = result
    except (OSError, ValueError, TypeError, KeyError, RecursionError) as exc:
        problem(
            "invalid_graph",
            pointer,
            "Вход или структура графа не прошли проверку.",
            exc,
            "Проверить формат протокола, параметры, границы, нумерацию вершин и полный список рёбер.",
        )
    out["violations"] = [x for x in issues if x["severity"] == "critical"]
    return out
