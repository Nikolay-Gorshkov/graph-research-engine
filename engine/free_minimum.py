"""Минимальный диаметр при свободном выборе всех предыдущих уровней."""

import json
import re
from collections import defaultdict
from functools import lru_cache
from math import isfinite
from pathlib import Path
from time import monotonic

from . import rules
from .codec import all_edges
from .free_block import block_bounds
from .free_cylinder import cylinder_bounds
from .free_model import Bound, Spec
from .free_wheel import wheel_bounds
from .free_witness import check_graph


def _returns(quota, others):
    """Минимум суммы xᵢ(xᵢ−1) при Σxᵢ=quota по остальным копиям."""
    q, r = divmod(quota, others)
    return others * q * (q - 1) + 2 * r * q


def _omissions(width, quota, others):
    """Минимум числа пар без перехода с обеих сторон на одну копию.

    При e рёбрах между двумя копиями не менее max(0,width−e) вершин
    каждой копии не имеют соседа в другой. Каждая пара таких вершин
    требует двух переходов, возможно через более высокий уровень.
    По всем остальным копиям сумма нехваток не меньше width*(others−quota).
    Минимизируем сумму квадратов целочисленных нехваток, как в §3.4.
    """
    if quota >= others:
        return 0
    q, r = divmod(width * (others - quota), others)
    return others * q * q + (2 * q + 1) * r


def _two_steps_possible(p: Spec) -> bool:
    """Необходимое условие диаметра два для цилиндра и блока.

    Считаем упорядоченные пути по средней вершине. За два шага
    без немедленного возврата есть L(L−1) вариантов на вершину
    с двумя переходами. Если из средней вершины xᵢ рёбер ведут в слой i,
    то Σxᵢ(xᵢ−1) путей обязаны вернуться в исходный слой. Минимум даёт
    максимально ровное распределение квоты. То же верно для цилиндров.

    Сначала вычитаем возможности без двойных переходов. Даже отдавая
    остальные пути самым нужным целям, внутри цилиндра останется
    не меньше residual непокрытых пар на колесо. При объединении
    уровней считаем в масштабе целого цилиндра без округления средних.
    """
    own = p.n * max(0, p.n - 1 - p.k * p.k)
    other = max(_omissions(p.n, p.l, p.w - 1), p.n * (p.n * (p.w - 1) - p.l * (1 + 2 * p.k)))
    pairs = p.n * p.l * (p.l - 1)
    residual = max(0, other + max(own, p.n * _returns(p.l, p.w - 1)) - pairs)
    if p.c == 1:
        return residual == 0
    span = p.n * p.w
    outside = max(_omissions(span, p.m, p.c - 1), span * (span * (p.c - 1) - p.m * (1 + 2 * (p.k + p.l))))
    return outside + max(p.w * residual, span * _returns(p.m, p.c - 1)) <= span * p.m * (p.m - 1)


def _route_bound(p: Spec) -> int:
    """Обобщение §4.1 на пути любой длины без немедленного возврата.

    Для двух копий возвращаемся ровно при чётном числе переходов на
    старшем уровне. Для трёх и более копий после второго перехода
    разрешаем оба варианта, заведомо расширяя множество возможных целей.
    """
    if p.stage == 1:
        return rules.moore(p.n, p.k)
    if p.degree == p.size - 1:
        return 1
    if _two_steps_possible(p):
        return 2
    quotas = (p.k, p.l, p.m)[: p.stage]
    copies = (1, p.w, p.c)
    counts = (p.n - 1, p.n * (p.w - 1), p.n * p.w * (p.c - 1))
    # Биты 1,2,4 соответствуют целям в своём колесе, в остальных колёсах
    # своего цилиндра и во всех остальных цилиндрах. Для любого объединения
    # этих множеств нужно не меньше разных путей, чем в нём вершин.
    need = {
        mask: sum(count for i, count in enumerate(counts) if mask & (1 << i))
        for mask in range(1, 1 << p.stage)
    }
    available = defaultdict(int)
    states = {(-1, 0, False): 1}
    depth = 0
    while True:
        depth += 1
        following = defaultdict(int)
        for (last, top, repeat), num in states.items():
            for level, quota in enumerate(quotas):
                ways = num * (quota - (level == last))
                if not ways:
                    continue
                new_top = max(level, top)
                multiple = repeat
                if level > top:
                    multiple = False
                elif level == top and top > 0:
                    multiple = copies[top] > 2 or not repeat
                following[level, new_top, multiple] += ways
                targets = 1 << new_top
                if multiple:
                    targets = targets - 1 if copies[new_top] == 2 else 2 * targets - 1
                available[targets] += ways
        if depth >= 3 and all(
            sum(v for m, v in available.items() if m & mask) >= n for mask, n in need.items()
        ):
            return depth
        states = following


def _inherit(p: Spec) -> Bound | None:
    """Если квоты хватает на все копии, один переход добавляет не более шага.

    Соединим одинаковые позиции в каждой паре копий. Остаток заполняется
    по приложению В для чётного размера копии, а при нечётном размере
    и чётной остаточной степени — разложением на 2-факторы. При нечётном
    размере копии и чётном числе копий для нечётной добавки разобьём копии
    на пары и на каждой вычтем два разных сдвига, возьмём один из них
    и дополним 2-факторами оставшегося чётного регулярного графа.
    """
    if p.stage == 3 and p.m >= p.c - 1:
        base = Spec(p.n, p.k, p.w, p.l)
    elif p.stage == 2 and p.l >= p.w - 1:
        base = Spec(p.n, p.k)
    else:
        return None
    best = min((b for b in _formulae(base) if b.hi is not None), key=lambda b: b.hi)
    return Bound(None, best.hi + 1, f"Переход между любыми копиями за шаг. Основание: {best.reason}")


def _settled(limits):
    """Более дорогие оценки избыточны, когда уже есть обе границы."""
    lo, hi = 0, None
    for bound in limits:
        if bound.lo is not None and bound.lo > lo:
            lo = bound.lo
        if bound.hi is not None and (hi is None or bound.hi < hi):
            hi = bound.hi
    # Противоречие тоже передаём в minimize для явного сообщения об ошибке.
    return hi is not None and lo >= hi


def _formulae(p: Spec) -> list[Bound]:
    if p.degree == p.size - 1:
        return [Bound(1, 1, "Полный граф")]
    if 2 * p.degree >= p.size - 1:
        return [Bound(2, 2, "У каждой несмежной пары есть общий сосед")]
    direct = (wheel_bounds, cylinder_bounds, block_bounds)[p.stage - 1](p)
    if _settled(direct):
        return direct
    # Вдоль кратчайшего пути замкнутые окрестности каждой третьей
    # вершины не пересекаются. Все допустимые графы связны (§1.2).
    direct.append(
        Bound(None, 3 * (p.size // (p.degree + 1)) - 1, "Непересекающиеся окрестности вдоль пути")
    )
    if (lifted := _inherit(p)) is not None:
        direct.append(lifted)
    return direct


def bounds(p: Spec) -> list[Bound]:
    """Доказательства, не требующие поиска конкретного графа."""
    limits = _formulae(p)
    if _settled(limits):
        return limits
    moore = rules.moore(p.size, p.degree)
    limits.append(Bound(moore, None, "Граница Мура"))
    if _settled(limits):
        return limits
    if p.stage > 1 and (value := _route_bound(p)) > moore:
        limits.append(Bound(value, None, "Подсчёт путей по типам переходов и целям"))
        if _settled(limits):
            return limits
    if p.stage < 3 and p.size <= 256:
        # При cap=None и h=None старая процедура не отбрасывает ни одного
        # колеса по диаметру. Из реестра Q не переносим никаких результатов.
        value, cert = rules.bound(p.n, p.k, p.w, p.l)
        if value > max(b.lo or 0 for b in limits):
            rule = next(t["id"] for t in cert if t["lb"] == value)
            limits.append(Bound(value, None, f"GRE, правило {rule} без ограничения на основание"))
    return limits


@lru_cache(maxsize=2)
def _examples(block=False):
    """Индекс по параметрам. Сами рёбра декодируем только по запросу."""
    filename = "free_blocks.jsonl" if block else "witness357.jsonl"
    path = Path(__file__).resolve().parents[1] / "research" / "inputs" / filename
    examples = {}
    if path.is_file():
        prefix = re.compile(rb'^\{"n":(\d+),"k":(\d+),"w":(\d+),"l":(\d+),')
        with path.open("rb") as records:
            for line in records:
                if not block and (match := prefix.match(line)):
                    key = tuple(map(int, match.groups()))
                else:
                    record = json.loads(line)
                    key = tuple(record["params"]) if block else tuple(record[k] for k in "nkwl")
                examples[key] = line
    return examples


def _expand(p, chords, external):
    return list(all_edges(p.n, p.w, chords, external))


def _paired_block(p):
    """Повторить один шаблон между всеми парами копий при M, кратном C−1."""
    from .free_full import full_edges
    from .free_switch import switch_edges
    from .free_three import three_edges

    q, remainder = divmod(p.m, p.c - 1)
    if remainder:
        return None
    pair = Spec(p.n, p.k, p.w, p.l, 2, q)
    for construct in (full_edges, three_edges, switch_edges):
        graph = construct(pair)
        if graph is not None:
            break
    else:
        return None
    if p.c == 2:
        return graph
    span = p.n * p.w
    inner = [(i, j) for i, j in graph if max(i, j) < span]
    cross = [(min(i, j), max(i, j) - span) for i, j in graph if min(i, j) < span <= max(i, j)]
    result = [(i + a * span, j + a * span) for a in range(p.c) for i, j in inner]
    result.extend((i + a * span, j + b * span) for b in range(p.c) for a in range(b) for i, j in cross)
    return result


def _candidates(p, target, deadline):
    from .free_joint import joint_edges

    if (graph := joint_edges(p)) is not None:
        yield graph, "Конструкция из двух групп по приложению В"
    if p.degree == p.size - 1:
        from itertools import combinations

        yield list(combinations(range(p.size), 2)), "Полный граф"
        return
    if p.stage == 3:
        if (graph := _paired_block(p)) is not None:
            yield graph, "Проверенная конструкция главы 4"
        if line := _examples(True).get((p.n, p.k, p.w, p.l, p.c, p.m)):
            yield [tuple(e) for e in json.loads(line)["edges"]], "Проверенный граф из free_blocks.jsonl"
    elif p.size <= 256:
        if line := _examples().get((p.n, p.k, p.w, p.l)):
            sample = json.loads(line)
            graph = _expand(p, sample["chords"], sample["external"])
            yield graph, "Повторно проверенный граф из witness357.jsonl"
    if p.stage == 1:
        from .free_wheel import wheel_chords

        yield _expand(p, wheel_chords(p.n, p.k), ()), "Конструкция колеса по квотам"
    elif 2 * p.k < p.n - 1:
        from .free_pairs import pair_edges

        if (graph := pair_edges(p)) is not None:
            yield graph, "Парные конструкции между колёсами"
    if p.stage < 3 and p.size <= 256:
        if p.stage == 2:
            from . import solver

            built = solver.construct(p.n, p.k, p.w, p.l, include_edges=True, free_base=True)
            if built["status"] == "verified":
                yield (
                    _expand(p, built["chords"], built["external"]),
                    "Конструкция GRE со свободным основанием",
                )
        # Цикл даёт D(H) ≤ ⌊N/2⌋ для любого H. Используем лишь примеры из ядра.
        ms = 35 if deadline is None else min(35, int(250 * (deadline - monotonic())))
        if ms >= 1:
            from . import _native

            found = _native.search(
                p.n,
                p.k,
                p.w,
                p.l,
                (),
                (),
                p.n // 2 if p.w > 1 else 0,
                target,
                ms,
                2026,
                b"",
                {"joint": p.w > 1},
            )
            if found["diameter"] < p.size:
                yield _expand(p, found["chords"], found["external"]), "Проверенный пример из ядра GRE"
    if p.size > 256:
        return
    from .free_seed import candidates

    for edges in candidates(p):
        yield edges, "Проверенная конструкция по квотам"


def _finite_check(p, target):
    """Есть ли специальная конечная проверка именно для этого порога?"""
    if p.n == 12 and p.k == 3 and p.c == 1:
        if (p.w, p.l, target) == (2, 2, 2):
            return "factors"
        if (p.w, p.l, target) == (3, 1, 3):
            return "cuts"
    return None


def _threshold(p, target, deadline):
    # Две конечные проверки исключают порог для всех колёс. Они не
    # переносят нижнюю оценку старой серии Q на более широкий класс.
    kind = _finite_check(p, target)
    if kind == "factors":
        from . import free_factors

        if (deadline is None or deadline - monotonic() >= 0.001) and free_factors.excluded(p):
            return "UNSAT", None, "Из 3326 колёс выделены 24 без коротких циклов и проверены дальние пары"
    if kind == "cuts":
        from . import free_cuts

        if free_cuts.excluded(p, deadline):
            return "UNSAT", None, "Проверены разрезы и биекции на всех 196 классах колёс"
    from . import free_sat

    answer, edges, reason = free_sat.decide(p, target, deadline)
    if answer != "UNKNOWN" or (deadline is not None and monotonic() >= deadline):
        return answer, edges, reason
    from . import free_fallback

    verdict, edges, detail = free_fallback.decide(p, target, deadline)
    return verdict, edges, f"{reason}. {detail}"


def minimize(p: Spec, *, seconds: float | None = None, edges: bool = False) -> dict:
    """Точный минимум или явно открытый интервал при исчерпании бюджета.

    При seconds=None поиск продолжается до доказательства. При seconds=0
    используются только математические границы. Свидетельство необязательно
    для точного значения, полученного из теоремы.
    """
    if seconds is not None and (type(seconds) not in (int, float) or not isfinite(seconds) or seconds < 0):
        raise ValueError("Лимит времени должен быть конечным и неотрицательным")
    deadline = None if seconds is None else monotonic() + seconds
    limits = bounds(p)
    lower = max((b for b in limits if b.lo is not None), key=lambda b: b.lo)
    upper = min((b for b in limits if b.hi is not None), key=lambda b: b.hi)
    lo, hi = lower.lo, upper.hi
    low_reason, high_reason = lower.reason, upper.reason
    witness, steps = None, []
    stop = None

    def pending():
        if lo > hi:
            raise RuntimeError(f"Границы противоречат друг другу: {lo} > {hi}. {low_reason}. {high_reason}")
        return lo < hi or (edges and witness is None)

    def time_left():
        return deadline is None or monotonic() < deadline

    if pending() and time_left() and p.size <= 2048:
        for graph, source in _candidates(p, lo, deadline):
            d = check_graph(p, graph)
            if d <= hi:
                witness = graph
                if d < hi:
                    hi, high_reason = d, source
            if not pending() or not time_left():
                break
            # Для оставшегося порога есть полный перебор по классам.
            # Сразу проверим его вместо повторного эвристического поиска.
            if witness is not None and hi == lo + 1 and _finite_check(p, lo):
                break

    while pending() and time_left():
        # При уже известном оптимуме это запрос лишь на выдачу графа.
        target = (lo + hi) // 2
        verdict, graph, detail = _threshold(p, target, deadline)
        steps.append(dict(target=target, status=verdict, detail=detail))
        if verdict == "UNKNOWN":
            stop = detail
            break
        if verdict == "UNSAT":
            lo, low_reason = target + 1, f"Исключён диаметр ≤ {target}. {detail}"
        elif verdict == "SAT":
            d = check_graph(p, graph)
            if d > target:
                raise RuntimeError("Полученный граф нарушает проверяемый порог")
            witness = graph
            if d < hi:
                hi, high_reason = d, f"Граф проверен, диаметр {d}. {detail}"
        else:
            raise RuntimeError("Неизвестный ответ решателя")

    if pending() and stop is None:
        stop = "Только оценки" if seconds == 0 else "Исчерпан лимит времени"
    result = dict(
        stage=p.stage,
        scope="free",
        params=dict(n=p.n, k=p.k, w=p.w, l=p.l, c=p.c, m=p.m),
        minimum=lo if lo == hi else None,
        proved=lo == hi,
        lb=lo,
        ub=hi,
        lower_reason=low_reason,
        upper_reason=high_reason,
        checks=steps,
    )
    if stop:
        result["stop"] = stop
    if edges:
        result["edges"] = witness
        result["witness_diameter"] = hi if witness is not None else None
    return result
