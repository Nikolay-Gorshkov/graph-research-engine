"""Точный поиск инволюции фиксированного основания для W=3, L=2 и N=2K+2."""

from functools import lru_cache
from itertools import combinations


def _bits(mask):
    """Индексы единиц от младшей к старшей."""
    while mask:
        bit = mask & -mask
        yield bit.bit_length() - 1
        mask ^= bit


def find(adj):
    """Возвращает перестановку, () при исключении диаметра два либо None без вывода.

    @param adj Проверенные множества соседей основания при N=2K+2.
    """
    if len(adj) > 80:
        return None
    return _search(tuple(sum(1 << x for x in row) for row in adj))


@lru_cache(maxsize=256)
def _search(rows, limit=4096):
    """Проверяет диаметр основания и ветвится по вершине с минимумом партнёров.

    @param rows Битовые строки матрицы смежности H.
    @param limit Лимит узлов, общий для всех ветвей.
    """
    n = len(rows)
    full = (1 << n) - 1
    allowed = [0] * n
    for a, b in combinations(range(n), 2):
        if rows[a] >> b & 1:
            continue
        if not rows[a] & rows[b]:
            return ()
        # Несоседи a,b должны иметь чётное число соседей только у a,
        # поскольку инволюция сохраняет это множество без неподвижных точек.
        if (rows[a] & ~rows[b]).bit_count() % 2 == 0:
            allowed[a] |= 1 << b
            allowed[b] |= 1 << a
    perm = [-1] * n

    def visit(free, choices):
        """Совмещает ещё не выбранные пары с очередным ребром инволюции."""
        nonlocal limit
        if not free:
            return tuple(perm)
        if limit <= 0:
            return None
        limit -= 1
        a = min(_bits(free), key=lambda x: choices[x].bit_count())
        for b in _bits(choices[a]):
            rest = free ^ (1 << a) ^ (1 << b)
            updated = choices.copy()
            for u in _bits(rest):
                # У оставшейся пары (u,v) должны различаться смежности
                # (u,a) и (v,b), а также (u,b) и (v,a).
                va = ~rows[a] if rows[b] >> u & 1 else rows[a]
                vb = ~rows[b] if rows[a] >> u & 1 else rows[b]
                updated[u] &= rest & va & vb
                if not updated[u]:
                    break
            else:
                perm[a], perm[b] = b, a
                answer = visit(rest, updated)
                if answer != ():
                    return answer
        return ()

    return visit(full, allowed)


def edges(n, perm):
    """Поднимает найденную инволюцию или тождество на три пары слоёв."""
    return tuple((a * n + i, b * n + perm[i]) for a, b in combinations(range(3), 2) for i in range(n))
