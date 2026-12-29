"""Явные построения для W≥4, L=1 и диаметра три.

Две доли. Если дополнение распадается на компоненты, которые можно
разделить на две совокупности по ≥2(W−1) вершин, между ними в основании
есть все рёбра. Для каждой пары слоёв выделяем четыре перехода всех
цветовых типов. Для любых двух целей выбираем переход с противоположными
цветами концов. Получаем путь с одним внутренним шагом в каждом слое.

Разностное покрытие. В каждой из m=W−1 групп есть вершины с метками
0,...,s−1. В первых N mod m группах дублируем метку номера группы
по модулю s. Между разными группами соединяем x,y при x+y ∈ A по модулю s,
где A−A = Z_s. Для любых x,y есть z с x+z,y+z ∈ A. В третьей группе
вершина z служит общим соседом, что даёт диаметр основания два.
Между каждой парой слоёв сопоставляем целые группы одинакового размера
и одинаковые исходные метки. Для этого на слоях назначаем циркулянт
степени r=N mod m, причём Wr чётно вследствие чётности NW и Wm.
Рёбрам циркулянта соответствуют группы с копией, прочим обычные.
Если ни одна из двух целей не в выделенной группе,
используем переход с меткой z. Иначе переходим от самой цели, затем
достаточно двух шагов в другом слое. При L=1 для диаметра два вне слоя
достижимо не более 2K+1 < N(W−1) вершин. Оба диаметра минимальны при
K<N−1 независимо от добавленных рёбер.

При N=ms и K≥(m−1)|A| достройка гарантирована. Достаточно |A|=O(√s),
например, по линейкам Вихмана (doi:10.1112/jlms/s1-38.1.465). Перебор
в _cover проверяет каждое покрытие независимо. При r>0 достройка
эвристическая, используются только положительные сертификаты.
"""

from functools import lru_cache
from itertools import chain, combinations, product
from math import gcd, isqrt

from . import layer_blocks, layer_coloring, layer_geometry, three_dense
from .codec import pairs
from .verify import rebuild


def _cross(n, w, left, right):
    """Резервирует по две вершины каждого цвета для каждого другого слоя."""
    free = [(iter(left), iter(right)) for _ in range(w)]
    result = []
    for a, b in combinations(range(w), 2):
        for i, j in product(range(2), repeat=2):
            result.append((a * n + next(free[a][i]), b * n + next(free[b][j])))
    rest = [chain(*row) for row in free]
    for a, b in layer_blocks._fill(w, n - 4 * (w - 1)):
        if a > b:
            a, b = b, a
        result.append((a * n + next(rest[a]), b * n + next(rest[b])))
    return tuple(result)


def construct(n, k, w, h):
    """Проверяет достаточный критерий для фиксированного H через компоненты дополнения."""
    target = 2 * (w - 1)
    if w < 4 or 2 * target > n or 2 * k < n or n * w % 2:
        return None
    parts = split(n, k, h, target)
    return _cross(n, w, *parts) if parts else None


def split(n, k, h, minimum):
    """Делит компоненты дополнения на две части с ≥minimum вершинами в каждой."""
    target = minimum
    if 2 * target > n or 2 * k < n:
        return None
    adj = rebuild(n, k, 1, 0, h)
    unseen = set(range(n))
    subsets = {0: ()}
    while unseen:
        root = min(unseen)
        unseen.remove(root)
        component = [root]
        for x in component:
            new = unseen - adj[x]
            unseen -= new
            component.extend(sorted(new))
        if len(component) > n - target:
            return None
        for size in tuple(subsets):
            total = size + len(component)
            if total in subsets or total > n - target:
                continue
            left = subsets[size] + tuple(component)
            if total >= target:
                return list(left), sorted(set(range(n)) - set(left))
            subsets[total] = left
    return None


def bipartite(n, k):
    """При 2K≥N возвращает хорды и доли полного двудольного подграфа."""
    if 2 * k < n or n * k % 2:
        raise ValueError("Для двудольного остова нужны 2K≥N и чётное NK")
    a = n // 2
    # Для нечётного N степень чётна и обе суммы степеней внутри долей чётны.
    # При чётном N и нечётном произведении a(K−a) делаем обе доли чётными.
    if n % 2 == 0 and a * (k - a) % 2:
        a -= 1
    b = n - a
    missing = [bytearray(n) for _ in range(n)]
    for start, size in ((0, a), (a, b)):
        degree = k - (n - size)
        for i, j in combinations(range(size), 2):
            if not layer_blocks._regular_pair(i, j, size, degree):
                missing[start + i][start + j] = missing[start + j][start + i] = 1
    order = three_dense._cycle(missing)
    h = tuple(
        (i, j)
        for i, j in combinations(range(n), 2)
        if 1 < j - i < n - 1 and not missing[order[i]][order[j]]
    )
    left = [i for i, v in enumerate(order) if v < a]
    right = [i for i, v in enumerate(order) if v >= a]
    return h, left, right


@lru_cache(maxsize=256)
def _cover(s, limit):
    """Проверяемая разностная линейка с соседними отметками 0,1."""
    if s == 3 and limit >= 2:
        return (0, 1)
    if limit * (limit - 1) < s - 1:
        return None
    for degree in range(max(3, (1 + isqrt(4 * s - 3)) // 2), limit + 1):
        marks = layer_geometry._shifts(degree, s)
        if marks:
            a = sorted({x % s for x in marks})
            if a[:2] == [0, 1] and len({(x - y) % s for x in a for y in a}) == s:
                return tuple(a)
    return None


@lru_cache(maxsize=256)
def _multiplier(m, s, k):
    """Межслойная биекция z→tz позволяет заменить A−A на A−tA.

    Берём A={0,...,h−1}. Для любых x,y нужен z с x+z и y+tz в A.
    Это возможно, когда циклические зазоры tA не превосходят h.
    Внутри слоя остаются разности h,...,⌊s/2⌋. Соседним на цикле
    группам добавляем суммы 2h−1,3h−1,... . Каждая даёт разности
    от (i−1)h до ih−1 с A. У группы любой из двух целей есть соседняя
    группа, отличная от обеих исходных. В ней и берём общего соседа.

    В частности, s=t²−1, t≥3, h=t всегда дают взаимно простой множитель
    t и зазоры t,...,t,t−1. При K=(m−1)t+2⌊s/(2t)⌋ все степени точные,
    так что достройка не нужна. С меньшей шириной h покрытие невозможно
    по h²≥s.
    """
    for h in range(isqrt(s - 1) + 1, k // (m - 1) + 1):
        repair = tuple(v + h - 1 for v in range(h, s // 2 + 1, h))
        cost = (m - 1) * h + 2 * len(repair)
        if cost > k or h > s // 2:
            continue
        for t in range(2, s):
            if gcd(t, s) != 1:
                continue
            marks = sorted((t * x) % s for x in range(h))
            if max(b - a for a, b in zip(marks, marks[1:] + [s])) <= h:
                return h, t, repair
    return None


def _cycle(m, s, extra):
    """Строит гамильтонов цикл только по суммам 0,1 и рёбрам к копиям."""
    # В порядке 0,1,−1,2,−2,... соседние метки в сумме дают 0 или 1.
    # Крайние метки дают те же суммы сами с собой. Из каждой строки
    # резервируем вершину для обратного хода. Остальных проходим зигзагом
    # в парах строк. При нечётном s начинаем с отдельной первой строки.
    labels = [((i + 1) // 2 if i % 2 else -i // 2) % s for i in range(s)]
    forward = []
    back = []
    if s % 2:
        forward.extend(i * s for i in [*range(2, m), 0])
        back.append(s)
    for t in range(s // 2):
        x, y = labels[s % 2 + 2 * t : s % 2 + 2 * t + 2]
        back.extend(((-t % m) * s + x, ((1 - t) % m) * s + y))
        for i in range(m - 1):
            # В двух соседних строках концы ребра лежат в разных группах.
            u = (i + 2) % m if i < m - 2 else 1
            v = 0 if i == 0 else i + 1
            forward.extend((((u - t) % m) * s + x, ((v - t) % m) * s + y))
    order = []
    for v in forward + back[::-1]:
        order.append(v)
        if v % s == (v // s) % s and v // s < extra:
            order.append(m * s + v // s)
    return order


def _complete(adj, k, complement=False, classes=None):
    """Достраивает степень, заменяя при необходимости одно добавленное ребро двумя.

    Обязательные рёбра не снимаются. Возвращает False при неудаче, без
    вывода о невозможности существования требуемого регулярного графа.
    """
    n = len(adj)
    free = [n - 1 - k if complement else k - len(row) for row in adj]
    if min(free) < 0:
        return False
    added = [set() for _ in range(n)]

    def available(u, v):
        return (classes is None or classes[u] != classes[v]) and v not in adj[u]

    def edge(u, v):
        adj[u].add(v)
        adj[v].add(u)
        added[u].add(v)
        added[v].add(u)

    order = sorted(range(n), key=lambda x: (-free[x], -len(adj[x])))
    for u in order:
        if not free[u]:
            continue
        choices = sorted(
            (v for v in order if v != u and free[v] and available(u, v)), key=lambda v: -free[v]
        )
        for v in choices[: free[u]]:
            edge(u, v)
            free[u] -= 1
            free[v] -= 1
        while free[u]:
            v = next((x for x in order if x != u and free[x]), u)
            if v == u and free[u] < 2:
                return False
            pair = next(
                (
                    (x, y)
                    for x in order
                    if x not in (u, v) and available(u, x)
                    for y in sorted(added[x])
                    if y not in (u, v) and available(v, y)
                ),
                None,
            )
            if pair is None:
                return False
            x, y = pair
            adj[x].remove(y)
            adj[y].remove(x)
            added[x].remove(y)
            added[y].remove(x)
            edge(u, x)
            edge(v, y)
            free[u] -= 1
            free[v] -= 1
    if complement:
        for i, row in enumerate(added):
            adj[i] = set(range(n)) - row - {i}
    return True


def _binary(n, k, w):
    """Два цвета внутри каждой из m≥5 групп, по ≥2 вершины каждого.

    Между группами i,j соседство задаётся равенством c_i xor c_j = f(i,j).
    Для разных i,j обе величины f(i,l) xor f(j,l) достижимы при l вне
    пары. Для цикла C_m, m≥7, есть сосед ровно одной вершины и несосед
    обеих, для C_5 и пути P_5 с изолированной точкой проверяется напрямую.
    Поэтому любые две вершины разных групп имеют общего соседа. В одной
    группе одноцветные вершины имеют одинаковых базовых соседей, а для
    разноцветных любой дополнительный сосед за пределами группы у одной
    из них служит общим. Требуем наличие такого соседа хотя бы для одного
    из двух цветов. Четыре перехода с разными цветовыми парами позволяют
    пройти между слоями тем же способом, что при разностном покрытии.

    При N=ms, чётном s≥4, достаточно K≥(m−1)s/2+1. Циклический порядок
    групп с нечётной суммой f обходит оба цвета за два оборота. Повторяем
    s/2 раз, меняя представителя. Порядок с чётной суммой f даёт один
    дополнительный 1-фактор. На шаге i→j из текущего цвета c идём к цвету
    1 xor c xor f(i,j), затем выходим из j другим цветом. Это покрывает
    каждый цвет ровно раз. Прочие степени до K<N/2 добираем внутри групп.
    При 2K≥N вызывающая функция уже применила двудольное построение.
    """
    m = w - 1
    s, r = divmod(n, m)
    if m < 5 or s < 4 or not n - s < 2 * k < n:
        return None

    def sign(i, j):
        if m == 6:
            return abs(i - j) == 1 and max(i, j) < 5
        return abs(i - j) in (1, m - 1)

    adj = [set() for _ in range(n)]

    def edge(u, v):
        adj[u].add(v)
        adj[v].add(u)

    groups = []
    classes = []
    # В нечётных группах чередуем избыток цветов для выравнивания степеней.
    turn = 0
    for i in range(m):
        size = s + (i < r)
        a = size // 2 + (size % 2 and turn % 4 in (0, 3))
        turn += size % 2
        first = len(classes)
        group = [list(range(first, first + a)), list(range(first + a, first + size))]
        for j, other in enumerate(groups):
            for c in range(2):
                for u, v in product(group[c], other[c ^ sign(i, j)]):
                    edge(u, v)
        groups.append(group)
        classes.extend([i] * size)

    if r == 0 and not s % 2:
        straight = list(range(m))
        # Для C_m перестановка меняет ровно три шага по циклу на диагонали.
        alternate = straight[:-3] + [m - 2, m - 1, m - 3]
        if m == 6:
            alternate = [0, 1, 2, 3, 5, 4]
        odd, even = (straight, alternate) if m % 2 else (alternate, straight)
        order = []
        c = 0
        for t in range(s // 2):
            for i, j in zip(odd * 2, (odd[1:] + odd[:1]) * 2):
                order.append(groups[i][c][t])
                c ^= sign(i, j)
        for i, j in zip(even, even[1:] + even[:1]):
            d = c ^ sign(i, j)
            for u, v in zip(groups[i][c], groups[j][1 - d]):
                edge(u, v)
            c = d
        extra = k - (m - 1) * (s // 2) - 1
        for i in range(m):
            for x, y in combinations(range(s), 2):
                if layer_blocks._regular_pair(x, y, s, extra):
                    edge(i * s + x, i * s + y)
    else:
        if any(min(len(adj[a[0]]), len(adj[b[0]])) >= k for a, b in groups):
            return None
        if not _complete(adj, k, classes=classes):
            return None
        try:
            order = three_dense._cycle([bytearray(j not in row for j in range(n)) for row in adj])
        except ValueError:
            # Условие Дирака не гарантировано. При неудаче продолжаем поиск.
            return None
    ports = [a[:2] + b[:2] + a[2:] + b[2:] for a, b in groups]
    perm = list(range(n))
    for row in ports:
        perm[row[1]], perm[row[2]] = row[2], row[1]
    return _result(n, w, order, adj, ports, perm)


@lru_cache(maxsize=32)
def candidate(n, k, w):
    """Возвращает точные хорды и переходы при L=1 либо None без вывода."""
    if w < 4 or n * w % 2 or n * k % 2 or k >= n - 1:
        return None
    m = w - 1
    if n >= 4 * m and 2 * k >= n:
        h, left, right = bipartite(n, k)
        return h, _cross(n, w, left, right)
    s, extra = divmod(n, m)
    if s < 3:
        return None
    a = _cover(s, k // (m - 1))
    multiplier = 1
    repair = ()
    if not a:
        special = None if extra else _multiplier(m, s, k)
        if not special:
            return _binary(n, k, w)
        width, multiplier, repair = special
        a = tuple(range(width))
    groups = [list(range(i * s, (i + 1) * s)) + ([m * s + i] if i < extra else []) for i in range(m)]
    order = _cycle(m, s, extra)
    adj = [set() for _ in range(n)]

    def edge(x, y):
        adj[x].add(y)
        adj[y].add(x)

    for i, j in combinations(range(m), 2):
        for v in groups[i]:
            x = v - i * s if v < m * s else i % s
            for z in a:
                y = (z - x) % s
                edge(v, j * s + y)
                if y == j % s and j < extra:
                    edge(v, m * s + j)
    for i in range(extra):
        edge(i * s + i % s, m * s + i)
    if extra or repair:
        for i in range(m):
            for z in repair:
                for x in range(s):
                    edge(i * s + x, (i + 1) % m * s + (z - x) % s)
        if not _complete(adj, k, complement=2 * k >= n):
            return _binary(n, k, w)
    else:
        # Каждый дополнительный сдвиг между двумя группами даёт 1-фактор.
        # При нечётном m и нечётном остатке s чётно, резервируем одну
        # степень внутри групп. Остаток сверх межгрупповой ёмкости также
        # добираем циркулянтом в каждой группе.
        cross = min((m - 1) * s, k)
        if m * cross % 2 or s * (k - cross) % 2:
            cross -= 1
        full, part = divmod(cross, m - 1)
        more = sorted(set(range(s)) - set(a))
        for i, j in combinations(range(m), 2):
            count = full - len(a) + layer_blocks._regular_pair(i, j, m, part)
            for z in more[:count]:
                for v in range(s):
                    edge(i * s + v, j * s + (z - v) % s)
        for i in range(m):
            for x, y in combinations(range(s), 2):
                if layer_blocks._regular_pair(x, y, s, k - cross):
                    edge(i * s + x, i * s + y)
    perm = [v // s * s + (v * multiplier) % s for v in range(n)] if multiplier != 1 else None
    return _result(n, w, order, adj, groups, perm)


def _result(n, w, order, adj, groups, perm):
    """Нумерует вершины по циклу и переставляет цели переходов внутри групп."""
    pos = [0] * n
    for i, v in enumerate(order):
        pos[v] = i
    h = pairs(
        (pos[u], pos[v])
        for u, row in enumerate(adj)
        for v in row
        if u < v and 1 < abs(pos[u] - pos[v]) < n - 1
    )
    e = layer_coloring._join(n, w, [[pos[v] for v in group] for group in groups])
    if perm is not None:
        e = tuple((u, v // n * n + pos[perm[order[v % n]]]) for u, v in e)
    return h, e
