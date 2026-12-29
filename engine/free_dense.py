"""Жадное покрытие остатков для цилиндров с L≥W−1.

Вершины колеса помечены элементами Z_N. Внутренние рёбра задают суммы
концов из B. Диагональные шаги x→x трактуем как нулевые. Для сохранения
степени заменяем их паросочетанием между вершинами с такими шагами.

Для двух слоёв используем переходы x→x+j, j∈J. Внутри слоя получаются
разности из (B−B)∪(J−J), между слоями суммы из (B+J)∪(B−J). Для трёх
и более слоёв берём отражения x→a−x с a∈A_ij=A_ji и A_ii=B.
Два отражения через слой h дают разности из A_ih−A_jh.

Каждая следующая метка выбирается по числу новых остатков. Предыдущие
решения не пересматриваются. Если покрытия не хватает, проверяем сам
граф, поскольку прямые рёбра и замена петель могут закрыть пропуски.
"""

from itertools import combinations

from .free_model import Spec


def _labels(p):
    n, w, k = p.n, p.w, p.k
    m = n // 2
    q, r = divmod(p.l, w - 1)
    pairs = list(combinations(range(w), 2))
    table = [[set() for _ in range(w)] for _ in range(w)]
    b = {0, 1} if n % 2 else {1, 3}
    forbidden = {m + 1} if n % 2 else {(i + m) % n for i in b if m % 2}
    repairs = [(0, m + 1)] if n % 2 else []
    for i in range(w):
        table[i][i] = b
    for i, j in pairs:
        table[j][i] = table[i][j]

    def diff(a, c):
        return {(x - y) % n for x in a for y in c}

    def between(sums, links):
        if w == 2:
            return diff(sums, links) | {(x + y) % n for x in sums for y in links}
        return diff(sums, links) | diff(links, sums)

    def cover(i, j):
        if w == 2 and i != j:
            return between(b, table[i][j])
        return set().union(*(diff(table[i][h], table[j][h]) for h in range(w)))

    def grow_wheel():
        own = cover(0, 0) if w == 2 else diff(b, b)
        mixed = [(table[i][j], between(b, table[i][j])) for i, j in pairs if table[i][j]]

        def score(add):
            more = diff(add, b) | diff(b, add) | diff(add, add)
            gain = len(more - own) * (1 if w == 2 else w)
            return gain + sum(len(between(add, links) - old) for links, old in mixed)

        # При нечётном N два соседних параметра дают две петли.
        # Их концы соединяем ребром с суммой, запрещённой в дальнейшем.
        if n % 2:
            free = set(range(n)) - b - forbidden
            options = (i for i in sorted(free) if (i + 1) % n in free and (i + m + 1) % n not in b)
            x = max(options, key=lambda a: score({a, (a + 1) % n}), default=None)
            if x is None:
                return False
            b.update((x, (x + 1) % n))
            forbidden.add((x + m + 1) % n)
            repairs.append((x * (m + 1) % n, (x + 1) * (m + 1) % n))
        else:
            options = (i for i in range(n) if i not in b and i not in forbidden)
            x = max(options, key=lambda a: score({a}), default=None)
            if x is None:
                return False
            b.add(x)
            # У чётной суммы x две петли, антиподы имеют сумму x+N/2.
            if x % 2 == 0:
                repairs.append((x // 2, x // 2 + m))
            if x % 2 == 0 or m % 2:
                forbidden.add((x + m) % n)
        return True

    def grow_pair(i, j):
        links = table[i][j]
        left, right, across = cover(i, i), cover(j, j), cover(i, j)
        via = [
            (table[h][u], cover(h, v))
            for h in range(w)
            if h != i and h != j
            for u, v in ((i, j), (j, i))
            if table[h][u]
        ]

        def score(a):
            back = diff({a}, links) | diff(links, {a})
            gain = len(back - left) + (len(back - right) if w > 2 else 0)
            gain += len(between(b, {a}) - across)
            return gain + sum(len(diff(other, {a}) - old) for other, old in via)

        free = set(range(n)) - links
        if w % 2 and r % 2 and min(j - i, w + i - j) == r // 2 + 1:
            free.discard(n - 1)
        links.add(max(sorted(free), key=score))

    for step in range(q + 1):
        # Продвигаем обе квоты соразмерно, чтобы учитывать общие разности.
        rounds = 4 * step if w == 2 else 2 * step + 1
        while len(b) < k and (2 * len(b) * q < rounds * k + (w > 2) or step == q):
            if not grow_wheel():
                return None
        for i, j in pairs:
            dist = min(j - i, w + i - j)
            if step < q or dist <= r // 2 or (r % 2 and 2 * dist == w):
                grow_pair(i, j)
    return table, repairs


def edges(p: Spec) -> list[tuple[int, int]] | None:
    """Вернуть один допустимый граф или None. Диаметр проверяется отдельно."""
    n, k, w = p.n, p.k, p.w
    if p.stage != 2 or p.l < w - 1 or 2 * k >= n - 1 or n > 63 or w > 16 or p.size > 128:
        return None
    if p.l >= n * (w - 1):
        return None
    result = _labels(p)
    if result is None:
        return None
    table, repairs = result
    # Суммы 1 и 3 задают цикл 0,1,2,−1,4,−3,... при чётном N.
    # При нечётном N путь 0,1,−1,2,−2,... замыкает первая замена петли.
    pos = [0] * n
    for i in range(n):
        if n % 2:
            x = (i + 1) // 2 if i % 2 else -i // 2
        else:
            x = 2 - i if i % 2 else i
        pos[x % n] = i
    inside = list(repairs)
    for a in table[0][0]:
        for x in range(n):
            y = (a - x) % n
            if x < y:
                inside.append((x, y))
    graph = [(i * n + pos[x], i * n + pos[y]) for i in range(w) for x, y in inside]
    for i, j in combinations(range(w), 2):
        for a in table[i][j]:
            for x in range(n):
                y = (a + x if w == 2 else a - x) % n
                graph.append((i * n + pos[x], j * n + pos[y]))
    r = p.l % (w - 1)
    if w % 2 and r % 2:
        # При нечётных W и r число N чётно. Отражение N−1−x
        # переводит чётные начала в нечётные концы следующего слоя.
        for i in range(w):
            j = (i + r // 2 + 1) % w
            for x in range(0, n, 2):
                graph.append((i * n + pos[x], j * n + pos[n - 1 - x]))
    return graph
