"""Минимальный диаметр при свободном выборе всех предыдущих уровней."""

import json
import re
from collections import defaultdict
from functools import lru_cache
from math import isfinite
from pathlib import Path
from time import monotonic

from . import free_bit_pairs, free_double, free_many, rules
from .codec import all_edges
from .free_block import _covering_shifts, block_bounds, block_template, recursive_edges, two_full_bound
from .free_cylinder import _SIX_FOURS, cylinder_bounds
from .free_model import Bound, Spec
from .free_wheel import _ruler_width, wheel_bounds
from .free_witness import check_graph, direct_diameter

try:
    from ._native import free_complete_layers as _complete_layers
except ImportError:
    _complete_layers = None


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


def _contacts_exclude_three(p: Spec) -> bool:
    """Группы партнёров (гл. 4). Диаметр ≤3 при M=1 и C≥4.

    В неполном цилиндре каждая группа контактов содержит ≥2 вершины.
    При степени 2C−5 размеры всех групп равны двум и партнёр единственного
    соседа в выделенной группе задаёт перестановку с циклами длины 3t.
    Поэтому 3 делит 2C(C−1). Проверяем необходимые условия без выбора
    основания. Для полного цилиндра разрешены одноэлементные группы.
    """
    size, degree = p.n * p.w, p.k + p.l
    if p.m != 1 or p.c < 4 or degree == size - 1:
        return False
    return (
        size < 2 * (p.c - 1)
        or degree < 2 * p.c - 5
        or (degree == 2 * p.c - 5 and (size != 2 * (p.c - 1) or p.c % 3 == 2))
    )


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
    # Трём непересекающимся классам целей достаточно выделить маршруты
    # только с одним переходом соответствующего уровня, а для своего
    # колеса — без переходов. При внутренней степени d и внешней q
    # получаем q(1 + 2d + 2d(d−1) + d²) = q(1 + 3d²) маршрутов длины ≤3.
    # Значит, проверка всех объединений классов на глубине 3 уже проходит.
    # Это сокращает подсчёт путей, но не доказывает существование графа.
    degree = p.k + p.l
    if (
        p.k * (1 + p.k * (p.k - 1)) >= p.n - 1
        and p.l * (1 + 3 * p.k * p.k) >= p.n * (p.w - 1)
        and p.m * (1 + 3 * degree * degree) >= p.n * p.w * (p.c - 1)
    ):
        return 3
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


_COMPLETE = Bound(1, 1, "Полный граф")
_DENSE = Bound(2, 2, "У каждой несмежной пары есть общий сосед")
_MATCHED = Bound(2, 2, "Паросочетания для каждой пары колёс по критерию §3.1 и конструкции _dense_matching")
_RULER = Bound(2, 2, "Разностная линейка и замена петель, engine/free_wheel.py")
_PACK = Bound(2, 2, "Упаковка пропусков двух цилиндров", free_double.edges)
_MANY = Bound(2, 2, "Разделение пропусков копий циклическим сдвигом", free_many.edges)
_LIFT = Bound(2, 2, "Продолжение паросочетания двух цилиндров на каждую пару копий", free_many.lift_edges)


_TWO_BITS = Bound(2, 2, "НИР §4.7, два типа паросочетаний между колёсами", free_bit_pairs.edges)


def _immediate(p):
    if p.n == 2 * p.k + 2 and free_bit_pairs.applicable(p):
        return _TWO_BITS
    degree, others = p.k + p.l + p.m, p.n * p.w * p.c - 1
    if 2 * degree >= others:
        return _COMPLETE if degree == others else _DENSE
    if p.w == 1:
        return _RULER if _ruler_width(p.n, p.k) else None
    if p.w == p.c == 2 and p.k == p.n - 1:
        return two_full_bound(p)
    if 2 * p.k >= p.n - 1 and p.l >= p.w - 1 and p.m >= p.w * (p.c - 1):
        # Обоснование и добор остатка см. _dense_matching и block_bounds.
        return _MATCHED
    if p.c == 2 and free_double.guaranteed(p):
        return _PACK if others < 128 else Bound(2, 2, _PACK.reason)
    # Эти построения работают за пределами малых шаблонов (128).
    # Выдаём рёбра в общей области явных конструкций из _search.
    if p.c >= 2 and free_many.diameter(p):
        return _MANY if others < 2048 else Bound(2, 2, _MANY.reason)
    if p.c > 2 and free_many.lift_possible(p):
        return _LIFT if others < 2048 else Bound(2, 2, _LIFT.reason)
    return None


def _formulae(p: Spec) -> list[Bound]:
    if known := _immediate(p):
        return [known]
    return _remaining_formulae(p)


def _remaining_formulae(p):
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
    """Границы без перебора. Допускают проверку фиксированных конструкций."""
    if known := _immediate(p):
        return [known]
    return _additional_bounds(p)


def _wheel_extension(p, limits):
    """Дополняем оценку колеса без загрузки конструкций для старших уровней."""
    if p.n >= 30 and max(b.lo or 0 for b in limits) <= 2:
        from . import free_wheel_two

        if free_wheel_two.applicable(p.n, p.k):
            reason = "Колесо по разностному сертификату или по расширению графа над конечным полем"
            limits.append(Bound(None, 2, reason, free_wheel_two.edges))
            return
    if p.n <= 512 and p.k <= 10:
        from . import free_wheel_long

        if d := free_wheel_long.upper(p.n, p.k):
            limits.append(Bound(None, d, "Циклические сдвиги в двух рядах колеса", free_wheel_long.edges))


def _additional_bounds(p):
    limits = _remaining_formulae(p)
    if _settled(limits):
        return limits
    moore = rules.moore(p.size, p.degree)
    limits.append(Bound(moore, None, "Граница Мура"))
    if _settled(limits):
        return limits
    # Если нижняя граница два, достаточно предъявить граф диаметра
    # два. Тогда не нужны дальнейший подсчёт путей и проверки запретов.
    # При неудаче сохраняем полученную оценку, не повторяя построение.
    if p.w == 1:
        _wheel_extension(p, limits)
        if _settled(limits):
            return limits
    tried = p.w > 1 and p.size <= 128 and max(b.lo or 0 for b in limits) == 2
    if tried:
        from .free_direct import append_bounds

        append_bounds(p, limits, 2)
        if _settled(limits):
            return limits
    if p.m == 1 and moore < 4 and _contacts_exclude_three(p):
        limits.append(Bound(4, None, "Группы партнёров при M=1 и C≥4"))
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
    if p.stage > 1 and not _settled(limits) and max(b.lo or 0 for b in limits) == 2:
        from .free_excess import exclusion as further_exclusion
        from .free_short import exclusion

        if reason := exclusion(p) or further_exclusion(p):
            limits.append(Bound(3, None, reason))
    if p.stage > 1 and p.size <= 128 and not _settled(limits):
        if p.stage == 2 and (d := direct_diameter(p)):
            limits.append(Bound(None, d, "Распределение концов по кругу слоёв"))
        if not _settled(limits) and (d := direct_diameter(p, recursive=True)):
            limits.append(Bound(None, d, "Аффинное соединение копий на каждом уровне"))
    if p.w > 1 and not tried and p.size <= 128 and not _settled(limits):
        from .free_direct import append_bounds

        append_bounds(p, limits, max(b.lo or 0 for b in limits))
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
        return switch_edges(p)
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
        yield graph, "Групповая конструкция по приложению В"
    if p.degree == p.size - 1:
        from itertools import combinations

        yield list(combinations(range(p.size), 2)), "Полный граф"
        return
    if p.stage == 3:
        if (graph := _paired_block(p)) is not None:
            yield graph, "Проверенная конструкция главы 4"
        if line := _examples(True).get((p.n, p.k, p.w, p.l, p.c, p.m)):
            yield [tuple(e) for e in json.loads(line)["edges"]], "Проверенный граф из free_blocks.jsonl"
    elif p.n == 4 and p.w % 6 == 0 and p.l == p.w - 3:
        # Шестёрки слоёв из доказательства cylinder_bounds. В разных
        # шестёрках у каждой пары слоёв есть тождественное паросочетание.
        links = [
            (offset + x, offset + y)
            for offset in range(0, p.size, 24)
            for x, row in enumerate(_SIX_FOURS)
            for y in row
        ]
        links.extend(
            (4 * j + x, 4 * i + x)
            for i in range(p.w)
            for j in range(i)
            if i // 6 != j // 6
            for x in range(4)
        )
        yield _expand(p, [(0, 2), (1, 3)], links), "Шестёрки слоёв по четыре вершины"
    elif p.size <= 256:
        if line := _examples().get((p.n, p.k, p.w, p.l)):
            sample = json.loads(line)
            graph = _expand(p, sample["chords"], sample["external"])
            yield graph, "Повторно проверенный граф из witness357.jsonl"
    if p.stage == 1:
        from .free_wheel import wheel_chords

        yield _expand(p, wheel_chords(p.n, p.k), ()), "Конструкция колеса по квотам"
    else:
        from .free_pairs import dense_edges, pair_edges

        construct = pair_edges if 2 * p.k < p.n - 1 else dense_edges
        if (graph := construct(p)) is not None:
            yield graph, "Парные конструкции между колёсами"
        if p.stage == 3 and (graph := block_template(p)) is not None:
            yield graph, "Сдвиги слоёв и аффинные паросочетания цилиндров"
        if p.c > 1 and _covering_shifts(p):
            yield recursive_edges(p, covering=True), "Покрытие цилиндров сдвигами и их разностями"
        if p.stage == 2 and p.size <= 128:
            from .free_layers import layer_edges

            if (graph := layer_edges(p)) is not None:
                yield graph, "Распределение концов по кругу слоёв"
        if (p.n, p.k, p.w, p.l, p.c) == (6, 3, 5, 3, 1):
            # В соседние слои идём по тождественным паросочетаниям.
            # Чётная позиция соединена с нечётной через один слой.
            links = [(6 * i + x, 6 * ((i + 1) % 5) + x) for i in range(5) for x in range(6)]
            links.extend((6 * i + x, 6 * ((i + 2) % 5) + x + 1) for i in range(5) for x in range(0, 6, 2))
            yield _expand(p, [(0, 3), (1, 4), (2, 5)], links), "Пять слоёв K₃,₃ с двумя типами переходов"
        if p.stage == 2 and (p.n, p.k, p.w, p.l) == (16, 3, 2, 3):
            yield (
                _expand(
                    p,
                    [(i, i + 8) for i in range(8)],
                    [(i, 16 + (i + s) % 16) for i in range(16) for s in (0, 1, 3)],
                ),
                ("Антиподы и три сдвига между слоями"),
            )
    if p.stage > 1 and p.size <= 128:
        yield recursive_edges(p), "Аффинное соединение копий на каждом уровне"
    if p.w == 2 and p.c == 1 and target == 2:
        from .prism_involutions import candidate

        if (graph := candidate(p, deadline)) is not None:
            yield graph, "Циркулянты с покрытием недостающих смещений двумя переходами"
    if p.stage < 3 and p.size <= 256 and _complete_layers is not None:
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
    if (p.n, p.k, p.w, p.l, p.c, target) == (6, 3, 5, 3, 1, 2):
        return "repeats"
    if p.n == 16 and (p.k, p.w, p.l, p.c, target) == (3, 2, 3, 1, 2):
        return "triangles"
    if p.n == 12 and p.k == 3 and p.c == 1:
        if (p.w, p.l, target) == (2, 2, 2):
            return "factors"
        if (p.w, p.l, target) == (3, 1, 3):
            return "cuts"
    return None


def _threshold(p, target, deadline):
    # Конечные проверки исключают порог для всех колёс. Они не
    # переносят нижнюю оценку старой серии Q на более широкий класс.
    kind = _finite_check(p, target)
    if kind == "repeats":
        # Отсутствие нативной проверки либо незаконченный обход не
        # исключают порог. Независимое доказательство: check_deficit.cpp.
        try:
            from ._native import free_repeats_verified

            budget = float("inf") if deadline is None else deadline - monotonic()
            verified = budget > 0 and free_repeats_verified(budget)
        except (ImportError, MemoryError):
            verified = False
        if deadline is not None and monotonic() >= deadline:
            return "UNKNOWN", None, "Истёк срок проверки повторов путей в пяти слоях"
        if verified:
            return "UNSAT", None, "Перебраны контакты пяти слоёв для K₃,₃ и треугольной призмы"
    if kind == "triangles":
        from . import free_sixteen

        if (deadline is None or deadline - monotonic() >= 0.015) and free_sixteen.excluded(p):
            return (
                "UNSAT",
                None,
                "Из 288 классов колёс ни один не допускает разбиения дальних пар на тройки",
            )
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
    используются границы и прямые конструкции без перебора. Свидетельство необязательно
    для точного значения, полученного из теоремы.
    """
    if seconds is not None and (type(seconds) not in (int, float) or not isfinite(seconds) or seconds < 0):
        raise ValueError("Лимит времени должен быть конечным и неотрицательным")
    deadline = monotonic() + seconds if seconds else None
    if edges:
        limits = bounds(p)
    elif known := _immediate(p):
        return _result(p, known.lo, known.hi, known.reason, known.reason, [])
    else:
        limits = _additional_bounds(p)
    lower = upper = limits[0]
    if len(limits) > 1:
        for b in limits:
            if b.lo is not None and (lower.lo is None or b.lo > lower.lo):
                lower = b
            if b.hi is not None and (
                upper.hi is None
                or b.hi < upper.hi
                or (edges and b.hi == upper.hi and upper.builder is None and b.builder is not None)
            ):
                upper = b
    lo, hi = lower.lo, upper.hi
    low_reason, high_reason = lower.reason, upper.reason
    if lo > hi:
        raise RuntimeError(f"Границы противоречат друг другу: {lo} > {hi}. {low_reason}. {high_reason}")
    if lo == hi and not edges:
        return _result(p, lo, hi, low_reason, high_reason, [])
    if seconds == 0:
        result = _result(p, lo, hi, low_reason, high_reason, [])
        result["stop"] = "Только оценки"
        if edges:
            result.update(edges=None, witness_diameter=None)
        return result
    if (
        lo == hi
        and p.w == 2
        and p.c <= 2
        and p.k == p.n - 1
        and p.n <= 512
        and _complete_layers is not None
        and (deadline is None or monotonic() < deadline)
    ):
        # Построение и проверка по той же матрице до выдачи пар.
        pair = _complete_layers(p.n, p.l, p.c, p.m)
        if pair is not None and pair[0] == hi:
            result = _result(p, lo, hi, low_reason, high_reason, [])
            result.update(edges=pair[1], witness_diameter=hi, witness_source="Паросочетания полных слоёв")
            return result
    graph = None
    if edges and upper.builder is not None and (deadline is None or monotonic() < deadline):
        graph = upper.builder(p)
        if graph is None or check_graph(p, graph) != hi:
            raise RuntimeError(f"Конструкция не воспроизвела верхнюю границу {hi}. {high_reason}")
    return _search(p, lo, hi, low_reason, high_reason, edges, deadline, graph)


def _search(p, lo, hi, low_reason, high_reason, edges, deadline, witness=None):
    """Поиск нужен только при открытом интервале или запросе списка рёбер."""
    steps = []
    witness_source = high_reason if witness is not None else None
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
                witness, witness_source = graph, source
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
            witness, witness_source = graph, detail
            if d < hi:
                hi, high_reason = d, f"Граф проверен, диаметр {d}. {detail}"
        else:
            raise RuntimeError("Неизвестный ответ решателя")

    if pending() and stop is None:
        stop = "Исчерпан лимит времени"
    result = _result(p, lo, hi, low_reason, high_reason, steps)
    if stop:
        result["stop"] = stop
    if edges:
        result["edges"] = witness
        result["witness_source"] = witness_source
        result["witness_diameter"] = hi if witness is not None else None
    return result


def _result(p, lo, hi, low_reason, high_reason, steps):
    return {
        "stage": p.stage,
        "scope": "free",
        "params": {"n": p.n, "k": p.k, "w": p.w, "l": p.l, "c": p.c, "m": p.m},
        "minimum": lo if lo == hi else None,
        "proved": lo == hi,
        "lb": lo,
        "ub": hi,
        "lower_reason": low_reason,
        "upper_reason": high_reason,
        "checks": steps,
    }
