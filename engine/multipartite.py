"""Полные равнодольные основания при W=3, L=2. Критерий в docs/three_layers.md."""

from .flip_pairs import edges


def parts(adj, k):
    """Находит доли полного q-дольного K-регулярного графа за O(N²)."""
    n = len(adj)
    m = n - k
    if n % m:
        return None
    free = set(range(n))
    groups = []
    while free:
        v = min(free)
        group = free - adj[v]
        if len(group) != m or any(adj[x] != adj[v] for x in group):
            return None
        groups.append(sorted(group))
        free -= group
    return groups


def _triples(q, m):
    """Выдаёт три номера долей и кратность для каждой ячейки."""
    if m == 2 * q:
        for i in range(q):
            for j in range(q):
                yield i, j, (i + j) % q, 2
    elif q % 2 == 0 and m == 2 * q - 1:
        # Продолжаем квадрат нечётного порядка по диагонали.
        # Другую трансверсаль с новым углом берём по одному разу.
        s = q - 1
        for i in range(s):
            for j in range(s):
                yield i, j, s if i == j else (i + j) % s, 1 if j == (i + 1) % s else 2
            yield i, s, 2 * i % s, 2
            yield s, i, 2 * i % s, 2
        yield s, s, s, 1
    else:
        for d in range((m + 1) // 2):
            e = d + int(q % 2 == 0 and d >= q // 2)
            for i in range(q):
                yield i, (i + d) % q, (i + d + e) % q, 1 if d == m // 2 else 2


def construct(groups):
    """Оптимальные внешние рёбра в исходной нумерации при фиксированном H."""
    q, m = len(groups), len(groups[0])
    n = q * m
    if m > 2 * q:
        return edges(n, range(n))
    if (q, m) == (2, 3):
        order = [x for pair in zip(*groups, strict=True) for x in pair]
        perm = [0] * n
        for x, j in zip(order, (1, 0, 4, 5, 2, 3), strict=True):
            perm[x] = order[j]
        return edges(n, perm)
    free = [[iter(row) for row in groups] for _ in range(3)]
    result = []
    for i, j, k, mult in _triples(q, m):
        a = [next(free[0][i]) for _ in range(mult)]
        b = [n + next(free[1][j]) for _ in range(mult)]
        c = [2 * n + next(free[2][k]) for _ in range(mult)]
        for t in range(mult):
            result.extend(((a[t], b[t]), (b[t], c[t]), (a[t], c[mult - t - 1])))
    return tuple(result)
