"""Воспроизводимый расчёт на трёх уровнях, НИР, редакция 13."""

from time import perf_counter

from . import free_minimum
from .free_model import Spec
from .free_witness import _python_diameter


def prefixes(p):
    return [Spec(p.n, p.k), Spec(p.n, p.k, p.w, p.l), p][: p.stage]


def references(reason):
    """Только использованные оценки. У вспомогательного метода может не быть теоремы."""
    rules = (
        ("Двоичное колесо", "§2.2, теорема 2.1 и §2.5, утверждение 2.6"),
        ("Мура", "§2.3, граница Мура"),
        ("спектральный запрет равенства Мура", "§2.5, колесо на 22 вершинах"),
        ("У каждой несмежной пары", "§1.4, пересечение окрестностей"),
        ("§2.5", "§2.5, утверждение 2.7"),
        ("§3.1, две треугольные", "§3.1, утверждение 3.1"),
        ("§3.2, L≥g", "§3.2, теорема 3.2"),
        ("§3.2, s≥6", "§3.2, теорема 3.2"),
        ("§3.3, N=2K+2", "§3.3, теорема 3.3"),
        ("инволюция между слоями", "§3.3, следствие 3.4"),
        ("§3.4 и приложение Б", "§3.4, утверждение 3.5 и приложение Б"),
        ("§4.1. Для двух", "§4.1, утверждение 4.1"),
        ("§4.1. При C=2", "§4.1, утверждение 4.1"),
        ("§4.2. По два", "§4.2, теорема 4.2 и следствие 4.3"),
        ("Теорема 4.7", "§4.3, теорема 4.7"),
        ("§4.5", "§4.5, теорема 4.8"),
        ("по приложению В", "§4.6, алгоритм 4 и приложение В"),
        ("§4.6. Группы", "§4.6, теорема 4.9"),
        ("Инволюция между всеми", "§3.3, следствие 3.4 и §4.1"),
        ("Продолжение паросочетания", "§4.4, перенос паросочетания"),
        ("§4.3. Три полных", "§4.3, теорема 4.4 и следствие 4.6"),
        ("§4.7", "§4.7, теорема 4.11"),
        ("Группы партнёров", "§4.8, утверждение 4.12"),
        ("Круг цилиндров", "§4.8"),
    )
    refs = [ref for key, ref in rules if key in reason]
    for sec in ("1.2", "2.2", "3.1", "3.2", "3.3", "3.4", "3.5", "4.1", "4.2", "4.3", "4.4", "4.6"):
        if "§" + sec in reason and not any("§" + sec in ref for ref in refs):
            refs.append("§" + sec)
    return list(dict.fromkeys(refs))


def _method(result):
    if any(check["status"] == "UNSAT" for check in result.get("checks", ())):
        return "Точная проверка порога"
    upper = result["upper_reason"]
    if upper.startswith("Граф проверен, диаметр"):
        return "Точная проверка порога"
    if "Жадное" in upper:
        return "Жадное построение и проверка границ"
    if any(s in upper for s in ("ядра GRE", "Циркулянты с покрытием", "из witness", "из free_blocks")):
        return "Проверка найденного примера и нижней границы"
    if result["proved"] and result["lower_reason"] == upper:
        if upper.startswith(("Полный", "У каждой", "НИР §3.3, N", "§4.2.", "§4.3.")):
            return "Точная формула"
        return "Конструктивное доказательство"
    return "Совпадение доказанных границ" if result["proved"] else "Оценки диаметра"


def verify_prefixes(p, graph, upper):
    """Ещё раз разобрать полный граф без C++ и измерить каждое основание в изоляции."""
    values = []
    for spec in prefixes(p):
        sub = graph if spec == p else [(u, v) for u, v in graph if u < spec.size and v < spec.size]
        values.append(_python_diameter(spec, sub))
    if values[-1] != upper:
        raise RuntimeError("Независимая проверка не подтвердила диаметр")
    return values


def solve(p, seconds, edges):
    started = perf_counter()
    result = free_minimum.minimize(p, seconds=seconds, edges=edges)
    for key in ("lower_reason", "upper_reason"):
        result[key] = result[key].replace("НИР v12 §2.2", "НИР v13 §2.2")
    graph = result.get("edges")
    values = verify_prefixes(p, graph, result["ub"]) if graph is not None else None
    reasons = " ".join(
        filter(None, (result["lower_reason"], result["upper_reason"], result.get("witness_source")))
    )
    result.update(
        vertex_count=p.size,
        edge_count=p.size * p.degree // 2,
        method=_method(result),
        threshold_search=bool(result.get("checks")),
        references=["§1.4, алгоритм 1", *references(reasons)],
        basis_diameters=values,
        verification="verified" if values else "no_witness" if edges else "not_requested",
        elapsed_seconds=perf_counter() - started,
    )
    return result


def study(p: Spec, *, seconds=5.0, edges=False, sequential=False):
    """Три независимых минимума. Подграфы блока проверяются отдельно от оптимизации."""
    if p.stage != 3:
        raise ValueError("Для трёх этапов нужны параметры блока")
    specs = prefixes(p)
    results = [solve(s, seconds, edges or s.size <= 2048) for s in specs]
    joint = "unknown"
    vector = results[2]["basis_diameters"]
    if vector is not None and vector == [r["lb"] for r in results]:
        joint = "proved"
    data = {"scope": "free", "stages": results, "joint": joint}
    if sequential:
        from .free_sequential import compare

        comparison = compare(specs, results, seconds, edges)
        data["joint"] = comparison["joint"]
        data["sequential"] = comparison["stages"]
    if not edges:
        for record in results:
            record.pop("edges", None)
    return data
