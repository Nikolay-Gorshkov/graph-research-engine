"""Подъём плотного цилиндра на произвольное число копий.

Строим дополнение F цилиндра и перестановку P так, что F и P(F)
не пересекаются. Между каждой парой копий ставим паросочетание
x -> P(x). Для непокрытой напрямую пары (x, P(y)) либо xy ребро
цилиндра, либо P(x)P(y) ребро цилиндра. Внутри цилиндра диаметр
не больше двух, поскольку его степень не меньше половины порядка.

Дополнительные рёбра меняют только внешнюю квоту. Перестановка P
действует в каждом колесе одним сдвигом, ещё до перенумерации по циклу.
"""

from .free_model import Spec


def _missing(n: int, h: int) -> tuple[int, list[tuple[int, int]]]:
    """h-регулярное дополнение колеса и сдвиг, разъединяющий его с собой."""
    pairs = []
    if n % 4 != 2 or h < n // 2 - 1:
        # Суммы 0,...,h не пересекаются со сдвигом на 2s.
        # Петли понизили степень у вершин с 2x в этом интервале.
        # Остальные вершины спариваются по сумме t, поскольку отражение
        # 2x -> 2t-2x сохраняет интервал на множестве возможных удвоений.
        t = h // 2
        for x in range(n):
            for z in range(h + 1):
                y = (z - x) % n
                if x < y and (z != t or 2 * x % n <= h):
                    pairs.append((x, y))
        return (n + 1) // 4, pairs

    # n=4q+2. На расстоянии d берём только рёбра с началами одной
    # чётности. Нечётные d дают паросочетания, чётные d идут парами
    # с противоположными чётностями начал и дают в сумме степень 2.
    q = n // 4
    odd = min(q, h)
    if (h - odd) % 2:
        odd -= 1
    extra = h - odd
    if extra > q:
        # Только h=2q при нечётном q. Последняя единица степени
        # использует две орбиты шага -2q длины 2q+1. Сдвиг +1 меняет
        # орбиту и увеличивает индекс на один. После удаления индекса
        # нуль берём пары (1,2),...,(2q-1,2q), два нуля соединяем.
        odd = q
        extra = q - 1
        pairs.append((0, n // 2))
        for start in (0, n // 2):
            for i in range(1, 2 * q, 2):
                x = (start - 2 * q * i) % n
                pairs.append((x, (x - 2 * q) % n))
    for j in range(odd):
        pairs.extend((x, (x + 2 * j + 1) % n) for x in range(0, n, 2))
    for j in range(extra):
        pairs.extend((x, (x + 2 * j + 2) % n) for x in range(j % 2, n, 2))
    return 1, pairs


def _cycle(adj: list[set[int]]) -> list[int]:
    """Конструктивное доказательство теоремы Дирака, без выбора вариантов графа."""
    n = len(adj)
    path = list(range(n))
    # Для каждой недостающей пары u,v на цикле разворачиваем участок
    # между ней и ребром x,y с ux,vy. На оставшемся пути такие x,y
    # есть, так как deg(u)+deg(v) >= n. Число пропусков строго падает.
    while True:
        i = next((i for i in range(n) if path[i] not in adj[path[i - 1]]), None)
        if i is None:
            return path
        u, v = path[i - 1], path[i]
        path = path[i:] + path[:i]
        j = next(j for j in range(1, n - 2) if path[j] in adj[u] and path[j + 1] in adj[v])
        path[: j + 1] = reversed(path[: j + 1])


def _layers(v: int, degree: int):
    """Распределение степени между парами копий, округление вверх на единицу."""
    base, rem = divmod(degree, v - 1)
    for i in range(v):
        for j in range(i + 1, v):
            dist = min(j - i, v - (j - i))
            # Нечётное v оставляет расстояние 1 последним в очереди.
            up = 2 * dist > v - rem if v % 2 else dist <= rem // 2 or (rem % 2 and 2 * dist == v)
            yield i, j, base + int(up)


def _layout(p: Spec) -> tuple[bool, int] | None:
    """Общие условия на сдвиги и предел числа пропусков в каждом стыке."""
    n, w, c = p.n, p.w, p.c
    hole = n * (w - 1) - p.l
    # При двух слоях и запасе по K берём сдвиги q и q+1.
    # Их сумма равна N/2, поэтому весь стык допускает ровно N/2
    # пропущенных соседей с каждой стороны даже для N=4q+2.
    split = w == 2 and n % 4 == 2 and 2 * p.k > n
    limit = n // 2 - (n % 4 == 2 and not split)
    if c < 3 or p.m < c - 1 or 2 * p.k < n or hole > limit * (w - 1):
        return None
    return split, limit


def diameter(p: Spec) -> int | None:
    """Точный минимум в области конструкции за O(1) арифметических операций.

    Из условий _layout следует K + L ≥ NW/2. У любой несмежной пары
    в цилиндре есть общий сосед. Дополнение колеса степени N−1−K
    допускает разъединяющий сдвиг по _missing, а K ≥ N/2 гарантирует
    цикл Дирака. В каждом стыке двух колёс можно убрать до limit
    паросочетаний, не пересекаясь с их сдвигом. Процедура _layers
    делит пропуски поровну с округлением. При нечётных W и числе
    пропусков на вершину резервируется последняя, нечётная сумма
    на соседних слоях, где округление всегда вниз. Поэтому половина
    соответствующего паросочетания не пересекается с полными.

    Условие M ≥ C−1 оставляет по полному паросочетанию между каждой
    парой цилиндров даже после резерва для нечётных C и M. По доводу
    в начале модуля этого достаточно. Диаметр меньше двух возможен
    только в полном графе, что однозначно определяется степенью.
    """
    if _layout(p) is None:
        return None
    return 1 if p.degree == p.size - 1 else 2


def edges(p: Spec) -> list[tuple[int, int]] | None:
    layout = _layout(p)
    if layout is None:
        return None
    split, limit = layout
    n, w, c = p.n, p.w, p.c
    hole = n * (w - 1) - p.l

    shift, missing = _missing(n, n - 1 - p.k)
    adj = [set(range(n)) - {x} for x in range(n)]
    for x, y in missing:
        adj[x].remove(y)
        adj[y].remove(x)
    order = _cycle(adj)
    label = [0] * n
    for i, x in enumerate(order):
        label[x] = i
    inside = [
        (i * n + label[x], i * n + label[y])
        for i in range(w)
        for x, row in enumerate(adj)
        for y in row
        if x < y
    ]
    half = w * hole % 2
    for i, j, miss in _layers(w, hole - half):
        # При нечётных W и hole оставляем половину последнего матча
        # вдоль каждого ребра ориентированного цикла слоёв. Чётная
        # вершина идёт к нечётной, так как последняя сумма нечётна.
        arc = half and j - i in (1, w - 1)
        stride = n % 4 == 2 and shift == 1 and not split
        last = n - 3 if stride else limit - 1

        # При n=4q+2 суммы 0,1,4,5,...,4q-4,4q-3 не пересекаются
        # со сдвигом на два, каждую сумму можно брать независимо.
        for x in range(n):
            for y in range(n):
                z = (x + y) % n
                if stride:
                    skip = z % 4 < 2 and 2 * (z // 4) + z % 4 < miss
                else:
                    skip = z < miss
                if arc and z == last and (x if j == i + 1 else y) % 2 == 0:
                    skip = True
                if not skip:
                    inside.append((i * n + label[x], j * n + label[y]))

    size = n * w
    result = [(i * size + x, i * size + y) for i in range(c) for x, y in inside]
    # При нечётных C,M оставляем вдоль цикла копий один свободный
    # сдвиг на пару. В чётном колесе он ведёт из чётной позиции в
    # нечётную. При нечётном N чётно W, спариваем соседние слои.
    lone = c * p.m % 2
    reserve = n if split or n % 2 else 1 + shift % 2
    for i, j, count in _layers(c, p.m - lone):
        arc = lone and j - i in (1, c - 1)
        if arc and i == 0 and j == c - 1:
            i, j = j, i
        for x in range(size):
            base, a = divmod(x, n)
            px = base * n + (a + shift + (base if split else 0)) % n
            source = i * size + base * n + label[a]
            for k in range(count):
                y = (px + k + int(arc and k >= reserve)) % size
                result.append((source, j * size + y // n * n + label[y % n]))
            if arc and (base if reserve == n else a) % 2 == 0:
                y = (px + reserve) % size
                result.append((source, j * size + y // n * n + label[y % n]))
    return result
