"""Явные свидетели для _sum_pairs и _sum_three, включая блок копий.

На каждую пару колёс ставится один и тот же двухслойный шаблон. Сначала
фиксируем K-регулярное основание и q общих сдвигов, где q — меньшая
из двух целых долей квоты. Дополнительные переходы не меняют основание.
"""

from math import isqrt

from . import prism_shifts, prism_sums
from .free_cylinder import _sum_three
from .free_model import Spec


def _labeled(n, count, sums, repairs, order, shifts, reflected=False):
    """Параметр N−1 оставляем последним при любой достройке сдвигов."""
    taken = set(shifts)
    for i in range(n):
        if len(shifts) == count:
            break
        if i not in taken:
            shifts.append(i)
    chords, links = prism_sums.build(n, sums, repairs, order, shifts, reflected=reflected)
    pos = [0] * n
    for i, x in enumerate(order):
        pos[x] = i
    sign = -1 if reflected else 1
    spare = [pos[sign * (x - 1) % n] for x in order]
    return chords, links, spare


def _interval(n, k, count, shifts):
    m = n // 2
    if n % 2:
        sums = range(k)
        repairs = [(i, i + m + 1) for i in range(k // 2)]
        order = [0] + [v for i in range(1, m + 1) for v in (i, n - i)]
    else:
        sums = range(1, k + 1)
        repairs = [(i, i + m) for i in range(1, k // 2 + 1)]
        order = [v for i in range(0, n, 2) for v in (i, (1 - i) % n)]
    return _labeled(n, count, sums, repairs, order, shifts)


def _template(n, k, q, count):
    """Создаём count столбцов паросочетаний. Для покрытия достаточно первых q."""
    if q < 2 or 2 * k >= n - 1:
        return None
    m = n // 2
    a = min(k, isqrt(m + 1))
    if q >= a - 1 + (m + a) // a:
        shifts = list(range(a))
        while shifts[-1] < m:
            shifts.append(min(m, shifts[-1] + a))
        return _interval(n, k, count, shifts)
    if n % 2 and (d := prism_shifts._width(n, k, q)):
        chords, links = prism_shifts._sums(n, k, count, d)
    elif not n % 2 and prism_sums._width(n, k, q) is not None:
        # _width берёт наименьшую допустимую ширину, поэтому увеличение
        # верхней границы q до count не меняет ни её, ни само основание.
        chords, links = prism_sums.even(n, k, count)
    elif prism_sums._reflects(n, k, q):
        data = prism_sums._odd_reflection(n) if n % 2 else prism_sums._even_reflection(n, k)
        return _labeled(n, count, *data, [0, 1], reflected=True)
    elif _sum_three(n, k, q):
        end = (n - k + 1) // 2
        shifts = [k // 2]
        while shifts[-1] < end:
            shifts.append(min(end, shifts[-1] + k))
        return _interval(n, k, count, shifts)
    else:
        return None
    # В _sums порядок столбцов m+1,...,m (по модулю N). В even
    # первым идёт 1, последним N−1. Обратная к первому столбцу
    # перестановка в обоих случаях является последней.
    spare = [0] * n
    for x, y in links[::count]:
        spare[y - n] = x
    return chords, links, spare


def _connect(edges, n, wheels, period, quota, rows, spare):
    """Подключаем все пары с различными остатками номера по period.

    Когда остаток квоты нечётный, вычитаем одну связь на расстоянии 1.
    При чётном числе колёс для этого хватает каждой второй пары. Иначе
    N чётно и резервная перестановка состоит из чётных циклов, поскольку
    в исходной нумерации меняет чётность. Выбираем через одну вершину
    каждого цикла, тогда их образы — ровно остальные вершины.
    """
    total = len(wheels)
    q, r = divmod(quota, total - total // period)
    partial = []
    if r % 2 and total % 2:
        seen = set()
        for x in range(n):
            while x not in seen:
                partial.append((x, spare[x]))
                seen.update((x, spare[x]))
                x = spare[spare[x]]
    for d in range(1, total // 2 + 1):
        if d % period == 0:
            continue
        half = 2 * d == total
        for i in range(total // 2 if half else total):
            left = n * wheels[i]
            right = n * wheels[(i + d) % total]
            edges.extend((left + x, right + y) for x, row in enumerate(rows) for y in row[:q])
            if r >= 2 and not (d == 1 and r % 2):
                edges.extend((left + x, right + y) for x, y in enumerate(spare))
            elif d == 1 and r % 2:
                if total % 2:
                    edges.extend((left + x, right + y) for x, y in partial)
                elif not i % 2:
                    edges.extend((left + x, right + y) for x, y in enumerate(spare))
        if d == 1 and r % 2:
            r -= 1
        elif r >= 2:
            r -= 2


def pair_edges(p: Spec) -> list[tuple[int, int]] | None:
    """Все рёбра в нумерации (цилиндр, слой, вершина) либо None вне области."""
    if p.w == 1:
        return None
    n, w, c = p.n, p.w, p.c
    quotas = [p.l // (w - 1)]
    if c > 1:
        quotas.append(p.m // (w * (c - 1)))
    count = max(quotas)
    plan = _template(n, p.k, min(quotas), count)
    if plan is None:
        return None
    chords, links, spare = plan
    rows = [[y - n for _, y in links[i : i + count]] for i in range(0, len(links), count)]
    base = [(x, (x + 1) % n) for x in range(n)]
    base.extend(chords)
    return _assemble(p, base, rows, spare)


def dense_edges(p: Spec):
    """Плотные колёса, по одному паросочетанию на каждую пару.

    В первом столбце стоит перестановка, переводящая нерёбра колеса
    в рёбра. Поэтому любые две вершины разных колёс соединены путём
    длины ≤2. Внутри колеса достаточно оценки по степени.
    """
    n, k = p.n, p.k
    if p.w == 1 or 2 * k < n - 1 or p.l < p.w - 1 or p.m < p.w * (p.c - 1):
        return None
    if n % 2 == 0:
        # Каждый пропущенный центр сдвиг на s−1 переводит в выбранный.
        # Гамильтонов цикл поочерёдно использует центры s−1 и s.
        s, m = n // 2, n - 1
        order = [m, s - 1] + [(s - 1 + j) % m for a in range(1, s) for j in (2 * a, -2 * a)]
        base = []
        for i in range(m - k, m):
            base.append((m, i))
            base.extend(((i - j) % m, (i + j) % m) for j in range(1, s))
        labels = [i * (s - 1) % m for i in range(m)] + [m]
        image = labels[1:m] + [labels[0], m]
    elif 2 * k == n - 1:
        # N=4u+1, самодополнительное колесо из _dense_matching.
        u = n // 4
        a, b, d, e = [list(range(i * u, i * u + u)) for i in range(4)]
        z = n - 1
        order = [z] + [v for pair in (*zip(a, b), *zip(d, e)) for v in pair]
        base = [(x, y) for left, right in ((a, b), (b, d), (d, e)) for x in left for y in right]
        base.extend((x, y) for group in (a, e) for x in group for y in group if x < y)
        base.extend((z, x) for x in a + e)
        labels, image = list(range(n)), d + a + e + b + [z]
    else:
        return None

    # Для чётного n в порядке labels первый столбец циклически
    # сдвигает 0..n-2 на 1. Резервный столбец (сдвиг аргумента на 1)
    # образует чётный цикл 0,2,...,n−2,n−1,1,3,...,n−3,0.
    pos = [0] * n
    for i, x in enumerate(order):
        pos[x] = i
    count = max(p.l // (p.w - 1), p.m // (p.w * (p.c - 1)) if p.c > 1 else 0)
    shifts = [0, *range(2, n), 1][:count]
    rows = [[] for _ in range(n)]
    spare = [0] * n
    for i, x in enumerate(labels):
        rows[pos[x]] = [pos[image[(i + j) % n]] for j in shifts]
        spare[pos[x]] = pos[image[(i + 1) % n]]
    return _assemble(p, [(pos[x], pos[y]) for x, y in base], rows, spare)


def _assemble(p, base, rows, spare):
    n, w, c = p.n, p.w, p.c
    edges = [(n * i + x, n * i + y) for i in range(w * c) for x, y in base]
    for j in range(c):
        _connect(edges, n, range(j * w, (j + 1) * w), w, p.l, rows, spare)
    if c > 1:
        order = [j * w + i for i in range(w) for j in range(c)]
        _connect(edges, n, order, c, p.m, rows, spare)
    for i, (x, y) in enumerate(edges):
        if x > y:
            edges[i] = y, x
    return edges
