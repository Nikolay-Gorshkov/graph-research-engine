"""Два типа паросочетаний для N=4h, K=2h−1 и WC≥5 (§4.7 НИР)."""

from itertools import combinations

from .free_model import Spec


def applicable(p: Spec) -> bool:
    return (
        p.n == 2 * p.k + 2
        and p.n % 4 == 0
        and p.n >= 12
        and p.w * p.c >= 5
        and p.l >= p.w - 1
        and p.m >= p.w * (p.c - 1)
    )


def _cycle(h):
    """Первые h−1 отображений дают тождество, последнее — цикл длины четыре."""
    x = y = 0
    order = []
    for _ in range(4):
        for i in range(h):
            order.append(4 * i + 2 * x + y)
            if i == h - 1:
                x, y = 1 - y, x
            elif h % 2 == 0 and i < 3:
                x, y = x ^ y, x
            else:
                x, y = y, x
    return order


def _second(w, c, i, j):
    """Второй цвет пары i<j. В каждой копии индуцирован один и тот же рисунок."""
    if w >= 5:
        if i // w != j // w:
            return False
        if w == 6:
            return (i % w, j % w) in {(0, 1), (0, 2), (0, 3), (1, 4), (2, 5)}
        return j - i in (1, w - 1)
    if w * c != 6:
        return j - i in (1, w * c - 1)
    if w == 2:
        return (i, j) in {(0, 2), (0, 3), (1, 2), (1, 4)}
    return (i, j) in {(0, 1), (0, 2), (3, 4), (3, 5), (0, 5), (1, 4)}


def edges(p: Spec) -> list[tuple[int, int]] | None:
    if not applicable(p):
        return None
    from .free_pairs import _assemble

    n, w, c = p.n, p.w, p.c
    order = _cycle(n // 4)
    pos = [0] * n
    for i, x in enumerate(order):
        pos[x] = i
    # В каждой четвёрке меняем оба бита. Между четвёрками стрелка i→j
    # означает равенство первого бита в i и второго в j.
    base = [(pos[x], pos[x ^ 3]) for x in range(n) if x % 4 < 2]
    for i, j in combinations(range(n // 4), 2):
        if j == n // 4 - 1 and i == 0:
            i, j = j, i
        for x in range(4):
            for b in range(2):
                base.append((pos[4 * i + x], pos[4 * j + 2 * b + x // 2]))

    # До двух полных паросочетаний используем выбранный цвет. Начиная
    # с двух, доступны сразу оба цвета. Для остатка резервируем x ↦ x XOR 3.
    q = p.l // (w - 1)
    r = p.m // (w * (c - 1)) if c > 1 else 0
    count = max(q, r)
    rows = []
    for x in order:
        row = [pos[x ^ 1], pos[x ^ 2], pos[x]]
        for j in range(4, min(n, count + 1)):
            group = (x // 4 + j // 4) % (n // 4)
            row.append(pos[4 * group + ((x % 4) ^ (j % 4))])
        if count == n:
            row.append(pos[x ^ 3])
        rows.append(row[:count])
    result = _assemble(p, base, rows, [pos[x ^ 3] for x in order])
    if q == 1 or r == 1:
        for index, (u, v) in enumerate(result):
            i, x = divmod(u, n)
            j, y = divmod(v, n)
            if i != j and (q if i // w == j // w else r) == 1:
                if order[x] ^ order[y] == 1 and _second(w, c, i, j):
                    result[index] = (u, j * n + pos[order[x] ^ 2])
    return result
