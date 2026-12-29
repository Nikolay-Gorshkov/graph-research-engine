"""Необходимые условия для диаметра два в трёх слоях с внешней степенью два."""

from itertools import permutations

from .flip_pairs import edges


def _next_blocks(adj, residual, h):
    """Ищет K_h без максимум одного ребра в (h−1)-регулярном остатке."""
    candidate = ()
    for v in sorted(residual):
        # У хотя бы одной вершины такой части все соседи остаются в ней.
        block = {v} | (adj[v] & residual)
        missing = []
        for u in block:
            if block - adj[u] - {u}:
                missing.append(u)
                if len(missing) > 2:
                    break
        if len(missing) > 2:
            continue
        candidate = sorted(missing) + sorted(block - set(missing)), sorted(residual - block)
        # При h=3 предпочитаем треугольник, если он есть.
        if h > 3 or not missing:
            break
    return candidate


def _pack(adj, block):
    """Разводит две копии дополнения на остатке из h+1 вершин."""
    missing = {v: set(block) - adj[v] - {v} for v in block}
    pairs = [(v, w) for v in block for w in missing[v] if v < w and len(missing[v]) == len(missing[w]) == 1]
    keep = set(block)
    removed = []
    while len(keep) > 6:
        v, w = pairs.pop()
        keep -= {v, w}
        removed.append((v, w))
    order = sorted(keep)
    for perm in permutations(order):
        p = dict(zip(order, perm))
        if all(p[w] in adj[p[v]] for v in order for w in missing[v]):
            break
    else:
        raise AssertionError("Не найдено разнесение пропущенных рёбер")
    # Новая изолированная пара в дополнении. Обмениваем один образ со старым.
    a = order[0]
    for v, w in removed:
        p[v], p[w], p[a] = p[a], w, v
    return p


def _boundary(adj, k):
    """Распознаёт независимую долю из N−K вершин и две компоненты на границе."""
    n = len(adj)
    s = n - k
    if s < 5 or k > 2 * s - 3:
        return None
    vertices = set(range(n))
    skipped = set()
    for v in range(n):
        if v in skipped:
            continue
        group = vertices - adj[v]
        if any(adj[u] != adj[v] for u in group):
            # Если u принадлежит доле из s вершин, все его несоседи входят в неё.
            # Тогда v также был бы в доле, а все строки group совпадали бы.
            skipped.update(group)
            continue
        group = sorted(group)
        if k == 2 * s - 3:
            return group, _next_blocks(adj, adj[v], s - 2)
        if k < 2 * s - 4 or s % 2:
            return group, ()
        # В каждой компоненте K_{s−2} без 1-фактора все расстояния ≤ 2.
        remaining = set(adj[v])
        blocks = []
        for _ in range(2):
            first = min(remaining)
            block = {first} | (adj[first] & remaining)
            for u in tuple(block):
                block.update(adj[u] & remaining)
            if len(block) != s - 2:
                return group, ()
            order = []
            for u in sorted(block):
                missing = block - adj[u] - {u}
                if len(missing) != 1:
                    return group, ()
                partner = missing.pop()
                if u < partner:
                    order.extend((u, partner))
            blocks.append(order)
            remaining -= block
        return group, blocks
    return None


def construct(adj):
    """Оптимальные внешние рёбра при N−K = α(H) ≥ 5 и K ≤ 2α(H)−3."""
    n = len(adj)
    result = _boundary(adj, len(adj[0]))
    if result is None:
        return None
    group, blocks = result
    if not blocks:
        return edges(n, range(n))
    x, y = blocks
    if len(y) == len(x) + 1:
        # Три пары U, V, P циклически переходят друг в друга с одним обменом.
        p = _pack(adj, y)
        for i in range(2):
            p[group[i]] = group[2 + (i ^ 1)]
            p[group[2 + i]] = x[i]
            p[x[i]] = group[i]
        for a, b in zip(group[4:], x[2:], strict=True):
            p[a], p[b] = b, a
        result = []
        for i in range(n):
            result.extend(((i, n + p[i]), (n + i, 2 * n + p[i]), (p[i], 2 * n + i)))
        return tuple(result)
    # В каждом слое своя нумерация четырёх общих блоков O, A, B, C.
    # Пары внутри блока занимают последовательные места 2i и 2i+1.
    a = group + x + y
    b = group[:2] + y + group[2:] + x
    c = group[:2] + x + y + group[2:]
    result = []
    for i in range(n):
        result.extend(((a[i], n + b[i]), (n + b[i], 2 * n + c[i]), (a[i], 2 * n + c[i ^ 1])))
    return tuple(result)


def _vertices(mask):
    while mask:
        yield (mask & -mask).bit_length() - 1
        mask &= mask - 1


def _independent(rows, mask):
    """Жадное независимое множество с выбором вершины минимальной степени."""
    selected = 0
    while mask:
        v = min(_vertices(mask), key=lambda x: (rows[x] & mask).bit_count())
        selected |= 1 << v
        mask &= ~(rows[v] | (1 << v))
    return selected


def _possible(rows, independent, budget):
    """Есть ли образ с допустимыми числами внешних соседей? None означает остановку."""
    n = len(rows)
    all_vertices = (1 << n) - 1
    s = independent.bit_count()
    supply = sorted((rows[v] & independent).bit_count() for v in _vertices(all_vertices ^ independent))

    def visit(chosen, options, full, need):
        # В options остаются только допустимые одиночные расширения.
        # В full из них оставлены смежные со всеми выбранными вершинами.
        nonlocal budget
        if budget <= 0:
            return None
        budget -= 1
        if not need:
            demand = sorted(s - (rows[v] & chosen).bit_count() for v in _vertices(all_vertices ^ chosen))
            spare = sum((rows[v] & chosen).bit_count() == s - 1 for v in _vertices(chosen))
            for a, b in zip(supply, demand):
                if b > a:
                    if b > a + 1 or not spare:
                        return False
                    spare -= 1
            return True

        while options.bit_count() >= need:
            bit = options & -options
            v = bit.bit_length() - 1
            options ^= bit
            if full & bit:
                # У v есть право на одного несоседа, пока у того тоже нет пропуска.
                allowed = options & (rows[v] | full)
            else:
                # v и единственный несосед x уже образовали пару.
                x = (chosen & ~rows[v]).bit_length() - 1
                allowed = options & rows[v] & rows[x]
            if allowed.bit_count() >= need - 1:
                result = visit(chosen | bit, allowed, full & allowed & rows[v], need - 1)
                if result is not False:
                    return result
        return False

    return visit(0, all_vertices, all_vertices, s)


def find(adj, budget=1024):
    """Ищет противоречие для фиксированного регулярного H при W=3, L=2.

    @param adj Множества соседей простого неориентированного основания.
    @param budget Число узлов проверки возможных образов независимого множества.
    @return Данные для повторения доказательства либо None без вывода.
    """
    n = len(adj)
    if not n or n - len(adj[0]) < 5:
        return None
    k = len(adj[0])
    special = _boundary(adj, k)
    if special is not None:
        group, blocks = special
        return None if blocks else dict(independent=group, reason="boundary")
    if n > 192:
        return None
    rows = [sum(1 << v for v in row) for row in adj]
    all_vertices = (1 << n) - 1
    independent = _independent(rows, all_vertices)
    # От каждого старта быстро строим ещё одно максимальное по включению множество.
    for seed in range(n):
        selected = 1 << seed
        mask = all_vertices & ~(rows[seed] | selected)
        while mask:
            bit = mask & -mask
            selected |= bit
            mask &= ~(bit | rows[bit.bit_length() - 1])
        if selected.bit_count() > independent.bit_count():
            independent = selected
    s = independent.bit_count()
    if s < 4:
        return None
    witness = list(_vertices(independent))
    # Из образа хотя бы s−2 вершин лежат вне независимого множества.
    required = (s - 2) * (s - 4) + s % 2
    available = min(k * (n - 2 * s), (s - 2) * (k - s) + s * (n - k - s))
    if required > available:
        return dict(independent=witness, reason="degree")
    # Любой цвет в образе встречается не более двух раз.
    groups = [witness]
    capacity = 2
    mask = all_vertices ^ independent
    while mask and capacity < s:
        group = _independent(rows, mask)
        groups.append(list(_vertices(group)))
        capacity += min(2, group.bit_count())
        mask ^= group
    if capacity < s:
        return dict(independent=witness, reason="colors", groups=groups)
    if _possible(rows, independent, budget) is False:
        return dict(independent=witness, reason="image")
    return None
