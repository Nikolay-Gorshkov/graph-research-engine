"""Два одинаковых циркулянта с переходами x → tx+j, j∈J.

В отличие от prism_shifts, диаметра два у самих колёс не требуем.
Пусть S содержит ноль и ориентированные шаги в колесе, t обратим
по модулю N. Из первого слоя во второй за ≤2 шага можно попасть
в tx+J+(S∪tS). Два перехода дают внутри второго слоя разности J−J,
внутри первого — те же разности, делённые на t. Поэтому достаточно
покрыть множество Z_N сдвигами J+(S∪tS), а дополнение к пересечению
S+S и t(S+S) покрыть разностями J−J. При этом t²=±1 позволяет
переставлять классы шагов {±s} попарно. Это приоритет поиска,
а не условие, обязательное для оптимума исходной задачи.

Перебор шаблонов ограничен. Отрицательный ответ не повышает нижнюю
границу. Найденный граф проверяется общим проверяющим алгоритмом GRE.
"""

from heapq import nsmallest
from itertools import combinations, islice
from math import gcd
from time import monotonic

from .free_model import Spec


def _templates(n, k, l, deadline):
    units = [t for t in range(1, (n + 1) // 2) if gcd(n, t) == 1]
    units.sort(key=lambda t: t * t % n not in (1, n - 1))
    # Позиции 0 и ±1 фиксированы. При нечётном K нужен антипод.
    fixed = {0, 1, n - 1}
    if k % 2:
        fixed.add(n // 2)
    candidates = combinations(range(2, (n + 1) // 2), k // 2 - 1)
    for index, extra in enumerate(islice(candidates, 4096)):
        if index % 32 == 0 and deadline is not None and monotonic() >= deadline:
            return
        steps = fixed.union(extra, (n - x for x in extra))
        missing = set(range(n)) - {(x + y) % n for x in steps for y in steps}
        if len(missing) > l * (l - 1):
            continue
        for t in units[:4]:
            required = missing.union(x * t % n for x in missing)
            if len(required) > l * (l - 1):
                continue
            mixed = steps.union(x * t % n for x in steps)
            if len(mixed) * l >= n:
                yield len(required), -len(mixed), extra, t, required, mixed


def _links(n, l, required, mixed, deadline):
    # Перенос J не меняет ни разностей, ни полноты смешанного покрытия.
    # Можно привязать первую обязательную разность к нулю.
    full = (1 << n) - 1
    covers = [sum(1 << ((x + s) % n) for s in mixed) for x in range(n)]
    delta = [(1 << x) | (1 << (-x % n)) for x in range(n)]
    budget = 2048

    def visit(selected, first, holes, remaining):
        nonlocal budget
        budget -= 1
        if not holes and not remaining:
            return selected
        free = l - len(selected)
        if remaining.bit_count() > free * len(mixed):
            return None
        if holes.bit_count() > free * (2 * len(selected) + free - 1):
            return None
        choices = []
        for x in range(first, n):
            if x in selected:
                continue
            left = holes
            for y in selected:
                left &= ~delta[x - y]
            rest = remaining & ~covers[x]
            if free == 1:
                if not left and not rest:
                    return (*selected, x)
            else:
                choices.append((left.bit_count() + rest.bit_count(), x, left, rest))
        for _, x, left, rest in sorted(choices):
            if budget <= 0 or (deadline is not None and monotonic() >= deadline):
                break
            if solution := visit((*selected, x), x + 1, left, rest):
                return solution
        return None

    if not required:
        return visit((0,), 1, 0, full ^ covers[0])
    shift = min(required)
    holes = sum(1 << x for x in required) & ~delta[shift]
    return visit((0, shift), 1, holes, full & ~covers[0] & ~covers[shift])


def candidate(p: Spec, deadline=None):
    """Вернуть рёбра одного цилиндра, если сработало ограниченное построение."""
    n, k, l = p.n, p.k, p.l
    if p.w != 2 or p.c != 1 or n > 128 or not 2 <= l <= 12 or k > 16 or n > l * (2 * k + 1):
        return None
    for _, _, extra, t, required, mixed in nsmallest(12, _templates(n, k, l, deadline)):
        if deadline is not None and monotonic() >= deadline:
            break
        if shifts := _links(n, l, required, mixed, deadline):
            from .prism_shifts import _edges

            base = [(x, (x + s) % n) for s in (1, *extra) for x in range(n)]
            if k % 2:
                base.extend((x, x + n // 2) for x in range(n // 2))
            return base + [(x + n, y + n) for x, y in base] + list(_edges(n, l, t, shifts))
    return None
