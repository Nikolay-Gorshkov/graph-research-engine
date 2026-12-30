"""Конечный цилиндр из §4.5 НИР v13 и его копии с диаметром блока два."""

from itertools import combinations

from .free_block import _switch
from .free_model import Spec


def _relations(s: int, u: int, a: int, b: int):
    """Построить A, B и E напрямую, без поиска паросочетаний.

    При b>0 для каждой метки есть d=h/2 индексов, по length на участок.
    При разных метках сумма номеров по модулю d задаёт d паросочетаний.
    Первые b идут в B, следующие min(b,d−b) в E.

    При одинаковых метках паросочетание задают сдвиг участка и сумма
    позиций на нём. Зная одно окончание, однозначно восстанавливаем другое
    в любом направлении. Нумеруем сначала по сдвигу, внутри него по сумме.
    Первые a паросочетаний составляют A. Для E остаётся взять max(0,2b−d)
    следующих. Их хватает, так как a+2b≤h. Симметрия E не требуется.
    """
    h = s * u
    length = s // 2 if b and u % 2 else s
    d = h // 2 if b else h

    def label_rank(r):
        if b and u % 2:
            wheel, x = divmod(r, s)
            return x // length, wheel * length + x % length
        return divmod(r, d)

    ranks = [label_rank(r) for r in range(h)]
    first, second, extra = set(), set(), set()
    for r, (label, x) in enumerate(ranks):
        for t, (other, y) in enumerate(ranks):
            if label != other:
                index = (x + y) % d
                if index < b:
                    second.add((r, t))
                elif index < 2 * b:
                    extra.add((r, t))
            else:
                shift = (y // length - x // length) % (d // length)
                index = shift * length + (x + y) % length
                if index < a:
                    first.add((r, t))
                elif index < a + max(0, 2 * b - d):
                    extra.add((r, t))
    return [label for label, _ in ranks], first, second, extra


def switch_edges(p: Spec) -> list[tuple[int, int]] | None:
    """Выдать все рёбра блока после переключений в одной копии шаблона."""
    if p.c < 2 or p.m < p.c - 1 or not _switch(p):
        return None
    s, u = p.n // 4, p.w // 2
    a = p.k - 2 * s + 1
    b = p.l - 4 * s * u + 2 * s
    labels, first, second, extra = _relations(s, u, a, b)
    fixed = first | second
    kept = fixed | extra

    # Порядок обхода колеса: пары 01 вперёд и 32 назад. Замыкающее
    # ребро 20 существует, поскольку (js,js) принадлежит A.
    cycle = [(i, x) for x in range(s) for i in (0, 1)]
    cycle += [(i, x) for x in reversed(range(s)) for i in (3, 2)]
    vertices = [(w, i, j * s + x) for w in range(2) for j in range(u) for i, x in cycle]
    number = {v: x for x, v in enumerate(vertices)}

    def adjacent(left, right):
        w, i, r = left
        v, j, t = right
        if i == j:
            if i % 2 == 0:
                return True
            if w != v:
                # Здесь и ниже w=0, v=1 по порядку нумерации.
                # Переключения удалили рёбра 11,33 ровно вне A∪B∪E.
                return (r, t) in kept
            if r // s != t // s:
                return False
            distance = abs(r - t)
            return min(distance, s - distance) <= (a - 1) // 2 or (a % 2 == 0 and 2 * distance == s)
        if i // 2 == j // 2:  # 01, 23
            return True
        if i % 2 != j % 2:  # 03, 12
            return False
        if i % 2 == 0:  # 02
            return (r, t) in (first if w == v else second)
        # 13: между группами были рёбра E, добавились все вне A∪B∪E.
        return w == v or (r, t) not in fixed

    size = len(vertices)
    cylinder = [(x, y) for x, y in combinations(range(size), 2) if adjacent(vertices[x], vertices[y])]
    edges = cylinder + [(size + x, size + y) for x, y in cylinder]
    for x, (w, i, r) in enumerate(vertices):
        partner = w ^ (i // 2) ^ labels[r], (i + 1) % 4, r
        edges.append((x, size + number[partner]))
    if (p.c, p.m) != (2, 1):
        from .free_many import lift_matching

        return lift_matching(p, edges)
    return sorted(edges)
