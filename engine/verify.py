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
        if type(a) is not int or type(b) is not int or a == b or min(a, b) < 0 or max(a, b) >= size:
            raise ValueError("Петля или недопустимый номер")
        edge = min(a, b), max(a, b)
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
    adj = rebuild(n, k, w, l, chords, external, full)
    out = metrics(adj, advanced)
    if expected is not None and out["diameter"] != expected:
        raise ValueError(f"Диаметр {out['diameter']} вместо {expected}")
    out["chord_lengths"] = dict(Counter(min(abs(i - j), n - abs(i - j)) for i, j in chords))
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
