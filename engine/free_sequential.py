"""Сравнение с последовательным выбором по формуле (1.8) НИР.

Нижняя оценка свободной задачи сохраняется при сужении класса. Её верхняя
оценка переносится лишь с проверенным свидетельством на подходящих основаниях.
Никакие результаты последовательной задачи не записываются в свободную.
"""

from math import isfinite
from sys import maxsize
from time import monotonic

from .free_fallback import _extend, _graphs, _poll
from .free_model import Spec
from .free_witness import check_graph


def _optimal(graphs, spec, value, deadline):
    for graph in graphs:
        _poll(deadline)
        if check_graph(spec, graph) == value:
            yield graph


def _candidates(specs, minima, deadline):
    """Фильтр на каждом пройденном уровне, без фиксации одного представителя."""
    graphs = _graphs(specs[0], deadline)
    for i, value in enumerate(minima):
        base, child = specs[i : i + 2]
        parents = _optimal(graphs, base, value, deadline)
        count, quota = (child.w, child.l) if i == 0 else (child.c, child.m)
        graphs = _extend(parents, base.size, count, quota, deadline)
    yield from graphs


def _universal(p):
    """Верхняя граница для каждого допустимого графа, включая последовательные."""
    if p.degree == p.size - 1:
        return 1
    if 2 * p.degree > p.size - 2:
        return 2
    return 3 * (p.size // (p.degree + 1)) - 1


def _checked_prefix(specs, ds, graph, index):
    """Проверить и сам граф, и диаметры его собственных оснований."""
    for level, spec in enumerate(specs[: index + 1]):
        part = graph
        if level + 1 < len(ds):
            part = [(u, v) for u, v in graph if u < spec.size and v < spec.size]
        if check_graph(spec, part) != ds[level]:
            raise RuntimeError("Неверный диаметр вложенного графа")
    return part


def _stage(specs, results, minima, seconds, edges):
    index = len(minima)
    p = specs[index]
    started = monotonic()
    deadline = started + seconds
    lo = results[index]["lb"]
    hi = results[index]["ub"] if not index else _universal(p)
    method = "Оценки для всего класса" if index else "Границы свободной задачи о колесе"
    witness = None
    checked = 0
    stop = None

    if None in minima:
        stop = "На предыдущем этапе минимум ещё не доказан"
    else:
        # Из проверенного блока можно извлечь и цилиндр, и колесо.
        # Одного совпадения последнего диаметра для этого недостаточно.
        for record in results[index:]:
            ds = record.get("basis_diameters")
            graph = record.get("edges")
            if ds is None or graph is None or ds[:index] != minima or ds[index] > hi:
                continue
            if ds[index] == hi and witness is not None:
                continue
            witness = _checked_prefix(specs, ds, graph, index)
            hi = ds[index]
            method = "Совпадение диаметров вложенных графов" if index else "Проверенное колесо"
            if hi == lo:
                break

        if lo < hi or (edges and witness is None):
            try:
                _poll(deadline)
                if p.size * p.degree // 2 > maxsize:
                    raise OverflowError
                for graph in _candidates(specs, minima, deadline):
                    _poll(deadline)
                    d = check_graph(p, graph)
                    checked += 1
                    if d < lo:
                        raise RuntimeError("Найден граф ниже доказанной границы")
                    if d < hi or (d == hi and witness is None):
                        hi, witness = d, graph
                        method = "Перебор допустимых продолжений"
                    if hi == lo and witness is not None:
                        break
                else:
                    _poll(deadline)
                    if not checked or witness is None:
                        raise RuntimeError("При допустимых параметрах отсутствует продолжение")
                    lo = hi
                    method = "Полный перебор по всем оптимальным основаниям"
            except TimeoutError:
                stop = "Только оценки" if not seconds else "Исчерпан лимит времени"
            except (MemoryError, OverflowError):
                stop = "Недостаточно памяти для перебора"

    if lo > hi:
        raise RuntimeError("Противоречие между границами последовательной задачи")
    answer = dict(
        stage=p.stage,
        scope="sequential",
        minimum=lo if lo == hi else None,
        lb=lo,
        ub=hi,
        proved=lo == hi,
        basis_diameters=[*minima, hi] if witness is not None else None,
        method=method,
        checked=checked,
        elapsed_seconds=monotonic() - started,
    )
    if stop:
        answer["stop"] = stop
    if edges:
        answer["edges"] = witness
    return answer


def compare(specs: list[Spec], results: list[dict], seconds: float, edges: bool = False) -> dict:
    """Сравнить три свободные задачи с последовательной, не меняя их результатов.

    Входом служат результаты с проверенными вложенными диаметрами. Лимит
    задаётся на перебор каждого этапа отдельно. При нуле доступны лишь
    универсальные оценки и уже предъявленные графы.
    """
    if type(seconds) not in (int, float) or not isfinite(seconds) or seconds < 0:
        raise ValueError("Нужен конечный неотрицательный лимит на каждый этап")
    if len(specs) != 3 or len(results) != 3 or specs[2].stage != 3:
        raise ValueError("Для сравнения нужны три этапа")
    p = specs[2]
    if specs[0] != Spec(p.n, p.k) or specs[1] != Spec(p.n, p.k, p.w, p.l):
        raise ValueError("Параметры оснований не согласованы с блоком")
    for spec, result in zip(specs, results, strict=True):
        params = result.get("params")
        if (params and spec != Spec(**params)) or result.get("scope", "free") != "free":
            raise ValueError("Для сравнения нужны свободные результаты с теми же параметрами")

    stages = []
    minima = []
    for _ in specs:
        stage = _stage(specs, results, minima, seconds, edges)
        stages.append(stage)
        minima.append(stage["minimum"])

    # Строгое разделение интервалов доказывает невозможность. Прерывание
    # перебора и несовпадение отдельных свидетелей такого вывода не дают.
    joint = "unknown"
    if any(s["lb"] > r["ub"] for s, r in zip(stages, results, strict=True)):
        joint = "impossible"
    elif stages[0]["proved"] and all(
        s["proved"] and s["minimum"] == r["lb"] for s, r in zip(stages[1:], results[1:], strict=True)
    ):
        # Для колеса классы тождественны. Два следующих равенства следуют
        # из D_i^посл = lb_i ≤ D_i^* ≤ D_i^посл, даже без отдельного графа.
        joint = "proved"
    return {"stages": stages, "joint": joint}
