"""Верификация из разметки, без вызова вычислительного ядра."""

from collections import Counter, deque
from itertools import combinations
from math import comb


def validate(n, k, w=1, l=0):
    """Проверяет диапазоны параметров, чётность сумм степеней и ёмкость слоёв.

    @param n Число вершин в колесе.
    @param k Степень вершины внутри колеса.
    @param w Число одинаковых слоёв.
    @param l Внешняя степень вершины в цилиндре.
    """
    if any(type(x) is not int for x in (n, k, w, l)):
        raise ValueError("Нужны целые параметры")
    if n < 4 or not 3 <= k < n or n * (k - 2) % 2:
        raise ValueError("Нужно N≥4, 3≤K<N и чётное N(K−2)")
    if w == 1 and l == 0:
        return
    if w < 2 or not 1 <= l <= n * (w - 1) or n * w * l % 2:
        raise ValueError("Нужно W≥2, 1≤L≤N(W−1) и чётное NWL")


def _edges(raw, size):
    """Нормализует неориентированные рёбра и отвергает повторы, петли и неверные номера.

    @param raw Исходные пары номеров вершин.
    @param size Число вершин графа.
    """
    result = set()
    for a, b in raw:
        if type(a) is not int or type(b) is not int or a == b or not (0 <= a < size and 0 <= b < size):
            raise ValueError("Петля или недопустимый номер")
        edge = (a, b) if a < b else (b, a)
        if edge in result:
            raise ValueError("Кратное ребро")
        result.add(edge)
    return result


def rebuild(n, k, w, l, chords, external=(), full=None):
    """Копирует одно размеченное колесо во все слои и проверяет квоты по типам рёбер.

    Номер вершины i в слое a равен a * n + i. Внутренние рёбра строятся из одного списка хорд.

    @param n Число вершин в колесе.
    @param k Степень вершины внутри колеса.
    @param w Число одинаковых слоёв.
    @param l Внешняя степень вершины в цилиндре.
    @param chords Хорды одной копии колеса.
    @param external Межслойные рёбра в сквозной нумерации.
    @param full Полное множество рёбер для сверки с восстановленным графом.
    @return Списки смежности восстановленного графа в виде множеств.
    """
    validate(n, k, w, l)
    if n * w > 96:
        # После проверки кратности и типов размеры списков дают обе квоты.
        # Второй экземпляр всех внутренних рёбер для этого не требуется.
        adj = [{(a - 1) % n, (a + 1) % n} for a in range(n)]
        for a, b in chords:
            if type(a) is not int or type(b) is not int or a == b or not (0 <= a < n and 0 <= b < n):
                raise ValueError("Петля или недопустимый номер")
            if b in adj[a]:
                if abs(a - b) in (1, n - 1):
                    raise ValueError("Ошибка в типе ребра")
                raise ValueError("Кратное ребро")
            adj[a].add(b)
            adj[b].add(a)
        if any(len(row) != k for row in adj):
            raise ValueError("Нарушена квота вершины")
        for offset in range(n, n * w, n):
            adj.extend({offset + u for u in row} for row in adj[:n])
        for a, b in _edges(external, n * w):
            if a // n == b // n:
                raise ValueError("Ошибка в типе ребра")
            adj[a].add(b)
            adj[b].add(a)
        if any(len(row) != k + l for row in adj):
            raise ValueError("Нарушена квота вершины")
        if full is not None:
            supplied = _edges(full, n * w)
            if 2 * len(supplied) != n * w * (k + l) or any(b not in adj[a] for a, b in supplied):
                raise ValueError("Граф не совпадает с восстановленными копиями")
        return adj
    h = _edges(chords, n)
    e = _edges(external, n * w)
    cycle = {(i, i + 1) for i in range(n - 1)} | {(0, n - 1)}
    if h & cycle or any(a // n == b // n for a, b in e):
        raise ValueError("Ошибка в типе ребра")
    for group, size, quota in [(h, n, k - 2), (e, n * w, l)]:
        deg = Counter(x for pair in group for x in pair)
        if len(group) * 2 != quota * size or any(deg[x] != quota for x in range(size)):
            raise ValueError("Нарушена квота вершины")
    edges = e | {(i * n + a, i * n + b) for i in range(w) for a, b in cycle | h}
    if full is not None and _edges(full, n * w) != edges:
        raise ValueError("Граф не совпадает с восстановленными копиями")
    adj = [set() for _ in range(n * w)]
    for a, b in edges:
        adj[a].add(b)
        adj[b].add(a)
    return adj


def metrics(adj, advanced=False):
    """Вычисляет расстояния между различными вершинами и проверяет связность.

    @param adj Списки смежности графа.
    @param advanced Вычислить дополнительные показатели расстояний и симметрии.
    """
    size = len(adj)
    if size < 2:
        raise ValueError("Для среднего расстояния нужны хотя бы две вершины")
    hist = Counter()
    ecc = []
    witness = None
    d = 0
    # Для тяжёлых проверок достаточно слоёв фронта. Считаем их
    # операциями Python int независимо от формата машинных слов ядра.
    fast = size > 96
    if fast:
        rows = [sum(1 << j for j in row) for row in adj]
    for i in range(size):
        if fast:
            front = seen = 1 << i
            level = 0
            while seen.bit_count() != size:
                nxt = 0
                while front:
                    bit = front & -front
                    front -= bit
                    nxt |= rows[bit.bit_length() - 1]
                    if (nxt | seen).bit_count() == size:
                        break
                front = nxt & ~seen
                if not front:
                    raise ValueError("Несвязный граф")
                seen |= front
                level += 1
                hist[level] += (front >> (i + 1)).bit_count()
            end = front.bit_length() - 1
        else:
            dist = [-1] * size
            dist[i] = 0
            q = deque([i])
            count = 1
            while q:
                end = q.popleft()
                for v in adj[end]:
                    if dist[v] < 0:
                        dist[v] = dist[end] + 1
                        q.append(v)
                        count += 1
                        if v > i:
                            hist[dist[v]] += 1
            if count != size:
                raise ValueError("Несвязный граф")
            level = dist[end]
        if level > d:
            d = level
            witness = [i, end]
        ecc.append(level)
    result = dict(
        diameter=d,
        radius=min(ecc),
        pair=witness,
        diametral=hist[d],
        distances=dict(hist),
        average=sum(x * y for x, y in hist.items()) / comb(size, 2),
    )
    if advanced:
        result["eccentricities"] = ecc
        common = Counter()
        far = [0] * size
        tri = cycles4 = 0
        for a, b in combinations(range(size), 2):
            c = len(adj[a] & adj[b])
            common[c] += 1
            cycles4 += comb(c, 2)
            if b in adj[a]:
                tri += c
            elif not c:
                far[a] += 1
                far[b] += 1
        result.update(common=dict(common), triangles=tri // 3, cycles4=cycles4 // 2, far=far)
        if size <= 512:
            import numpy as np

            mat = np.zeros((size, size))
            for i, row in enumerate(adj):
                mat[i, list(row)] = 1
            result["spectrum"] = np.linalg.eigvalsh(mat).round(9).tolist()
    return result


def _compact(n, k, w, l, chords, external, *, separate=False):
    """Проверяет разметку и строит маски без множества всех рёбер цилиндра."""
    size = n * w
    bits = [1 << i for i in range(size)]
    base = [[(i - 1) % n, (i + 1) % n] for i in range(n)]
    masks = [bits[a] | bits[b] for a, b in base]
    lengths = {}
    for a, b in chords:
        if type(a) is not int or type(b) is not int or a == b or not (0 <= a < n and 0 <= b < n):
            raise ValueError("Петля или недопустимый номер")
        delta = abs(a - b)
        if masks[a] & bits[b]:
            if delta == 1 or delta == n - 1:
                raise ValueError("Ошибка в типе ребра")
            raise ValueError("Кратное ребро")
        masks[a] |= bits[b]
        masks[b] |= bits[a]
        if not separate:
            base[a].append(b)
            base[b].append(a)
        length = delta if delta <= n - delta else n - delta
        lengths[length] = lengths.get(length, 0) + 1
    if any(row.bit_count() != k for row in masks):
        raise ValueError("Нарушена квота вершины")
    rows = [mask << offset for offset in range(0, size, n) for mask in masks]
    if separate:
        links = [[] for _ in range(size)]
    else:
        links = base.copy()
        for offset in range(n, size, n):
            links.extend([offset + x for x in row] for row in base)
    for a, b in external:
        if type(a) is not int or type(b) is not int or a == b or not (0 <= a < size and 0 <= b < size):
            raise ValueError("Петля или недопустимый номер")
        if a // n == b // n:
            raise ValueError("Ошибка в типе ребра")
        if rows[a] & bits[b]:
            raise ValueError("Кратное ребро")
        rows[a] |= bits[b]
        rows[b] |= bits[a]
        links[a].append(b)
        links[b].append(a)
    quota = l if separate else k + l
    if any(len(row) != quota for row in links):
        raise ValueError("Нарушена квота вершины")
    return rows, links, lengths


def _unions(rows, n):
    """Строит общую для всех слоёв схему объединений замкнутых окрестностей.

    Двоичное деление по старшему различающемуся разряду номеров вершин
    даёт два непустых непересекающихся подмножества. Один и тот же набор
    вершин вычисляется один раз. В частности, у полного H достаточно
    n−1 объединений на слой, у H без паросочетания достаточно O(n log n).
    """
    operations = []
    known = {}

    def index(mask):
        hi = mask.bit_length() - 1
        lo = (mask & -mask).bit_length() - 1
        if lo == hi:
            return hi
        if mask not in known:
            width = 1 << ((hi ^ lo).bit_length() - 1)
            split = hi & -width
            left = mask & ((1 << split) - 1)
            operations.append((index(left), index(mask ^ left)))
            known[mask] = n + len(operations) - 1
        return known[mask]

    layer = (1 << n) - 1
    roots = [index((rows[i] & layer) | (1 << i)) for i in range(n)]
    return operations, roots


def _balls(rows, links, layer=0):
    """Вычисляет все замкнутые шары B_t(x) объединением B_{t−1}(y), y∼x.

    Разность соседних шаров даёт точное расстояние. Для больших диаметров
    после шести шагов продолжаем поиск только по очередному фронту.
    """
    size = len(rows)
    full = (1 << size) - 1
    reached = [r | (1 << i) for i, r in enumerate(rows)]
    hist = {1: sum(map(int.bit_count, rows)) // 2}
    if layer:
        operations, roots = _unions(rows, layer)
    diameter = 1
    radius = size
    witness = [0, rows[0].bit_length() - 1]
    previous = reached
    while diameter < 6 and not all(row == full for row in reached):
        previous = reached
        reached = previous.copy()
        diameter += 1
        if radius == size and full in previous:
            radius = diameter - 1
        count = 0
        for i, seen in enumerate(previous):
            if layer and i % layer == 0:
                # Входами схемы служат шары предыдущего радиуса. В них уже
                # могут присутствовать вершины из любых других слоёв.
                local = previous[i : i + layer]
                for a, b in operations:
                    local.append(local[a] | local[b])
            if seen == full:
                continue
            ball = local[roots[i % layer]] if layer else seen
            for v in links[i]:
                ball |= previous[v]
                if ball == full:
                    break
            if ball == seen:
                raise ValueError("Несвязный граф")
            new = ball ^ seen
            if count == 0:
                witness = [i, new.bit_length() - 1]
            count += new.bit_count()
            reached[i] = ball
        hist[diameter] = count // 2
    if radius == size and full in reached:
        radius = diameter
    for i, seen in enumerate(reached):
        if seen == full:
            continue
        front = seen ^ previous[i]
        level = 6
        while seen != full:
            ball = seen
            while front and ball != full:
                top = front.bit_length() - 1
                front ^= 1 << top
                ball |= rows[top]
            if ball == seen:
                raise ValueError("Несвязный граф")
            front = ball ^ seen
            seen = ball
            level += 1
            hist[level] = hist.get(level, 0) + (front >> (i + 1)).bit_count()
        if level > diameter:
            diameter = level
            witness = [i, front.bit_length() - 1]
        radius = min(radius, level)
    return dict(
        diameter=diameter,
        radius=radius,
        pair=witness,
        diametral=hist[diameter],
        distances=hist,
        average=sum(x * y for x, y in hist.items()) / comb(size, 2),
    )


def _dense(size, degree, *, rows=None, adj=None):
    """В проверенном регулярном графе степени ≥ size/2 несмежные вершины
    имеют общего соседа, поскольку два множества соседей лежат в size−2
    позициях. Эксцентриситет всех вершин равен одному и тому же диаметру.
    """
    pairs = comb(size, 2)
    edges = size * degree // 2
    diameter = 1 if edges == pairs else 2
    if rows is not None:
        # Та же последняя вершина в порядке битовых масок, что и у _balls.
        far = rows[0] if diameter == 1 else ((1 << size) - 1) ^ (rows[0] | 1)
        end = far.bit_length() - 1
    else:
        # При малом порядке metrics выбирает последнюю вершину в очереди
        # обхода из 0. Повторяем только порядок добавления первых двух слоёв.
        seen = adj[0] | {0}
        end = list(adj[0])[-1]
        for u in adj[0]:
            if len(seen) == size:
                break
            for v in adj[u]:
                if v not in seen:
                    seen.add(v)
                    end = v
    return dict(
        diameter=diameter,
        radius=diameter,
        pair=[0, end],
        diametral=edges if diameter == 1 else pairs - edges,
        distances={1: edges} if diameter == 1 else {1: edges, 2: pairs - edges},
        average=(2 * pairs - edges) / pairs,
    )


def check(n, k, w, l, chords, external=(), expected=None, full=None, advanced=False):
    """Восстанавливает граф, пересчитывает диаметр и распределение длин хорд.

    @param n Число вершин в колесе.
    @param k Степень вершины внутри колеса.
    @param w Число одинаковых слоёв.
    @param l Внешняя степень вершины в цилиндре.
    @param chords Хорды одной копии колеса.
    @param external Межслойные рёбра в сквозной нумерации.
    @param expected Ожидаемый диаметр, если он известен.
    @param full Полное множество рёбер для сверки с восстановленным графом.
    @param advanced Вычислить дополнительные показатели расстояний и симметрии.
    """
    validate(n, k, w, l)
    dense = not advanced and 2 * (k + l) >= n * w
    if not advanced and full is None and 96 < n * w <= 4096:
        separate = dense or (w > 1 and n <= 512 and k >= 32 and 3 * k >= n and l < k)
        rows, links, lengths = _compact(n, k, w, l, chords, external, separate=separate)
        out = _dense(n * w, k + l, rows=rows) if dense else _balls(rows, links, n if separate else 0)
    else:
        chords = tuple(chords)
        adj = rebuild(n, k, w, l, chords, external, full)
        out = _dense(n * w, k + l, adj=adj) if dense and n * w <= 96 else metrics(adj, advanced)
        lengths = dict(Counter(min(abs(i - j), n - abs(i - j)) for i, j in chords))
    if expected is not None and out["diameter"] != expected:
        raise ValueError(f"Диаметр {out['diameter']} вместо {expected}")
    out["chord_lengths"] = lengths
    return out


def verify_record(record, advanced=False):
    """Проверяет граф из словаря по параметрам, рёбрам и записанному диаметру.

    @param record Данные одного представителя.
    @param advanced Вычислить дополнительные показатели расстояний и симметрии.
    """
    return check(
        *(record[x] for x in ("n", "k", "w", "l", "chords", "external")),
        expected=record.get("diameter"),
        full=record.get("edges"),
        advanced=advanced,
    )
