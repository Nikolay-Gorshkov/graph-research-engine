"""Двукратные системы троек с одинаковым типом окрестностей (docs/critical_layers.md)."""

from functools import lru_cache
from random import Random

from .layer_cyclic import cyclic


def applies(n, k, w, l):
    """Проверяет параметры критической серии."""
    return w >= 4 and n == 2 * (w - 1) and k == n - 3 and l == 1


def complement_cycles(adj):
    """Обходит циклы дополнения проверенного основания от меньшей вершины к меньшему соседу."""
    vertices = set(range(len(adj)))
    missing = [vertices - row - {i} for i, row in enumerate(adj)]
    if any(len(row) != 2 for row in missing):
        raise ValueError("Дополнение должно быть 2-регулярным")
    cycles = []
    for i in range(len(adj)):
        if i not in vertices:
            continue
        cycle = []
        u = i
        while u in vertices:
            cycle.append(u)
            vertices.remove(u)
            u = min(missing[u] & vertices, default=i)
        if len(cycle) < 3 or i not in missing[cycle[-1]]:
            raise ValueError("Ожидался цикл дополнения")
        cycles.append(tuple(cycle))
    return tuple(sorted(cycles, key=lambda c: (len(c), c)))


def design(lengths):
    """Возвращает тройки слоёв, () при невозможности, None при исчерпании бюджета.

    Принимает длины циклов дополнения, до стягивания пар. Два экземпляра одной
    тройки записываются дважды. Перестановка циклов не меняет ни задачу, ни ответ.
    """
    return _design(tuple(sorted(lengths)))


@lru_cache(maxsize=256)
def _design(lengths):
    if not lengths or any(type(n) is not int or n < 3 for n in lengths):
        raise ValueError("Ожидались длины циклов простого графа")
    if any(n % 2 for n in lengths):
        return ()
    sizes = tuple(n // 2 for n in lengths)
    w = 1 + sum(sizes)
    if w < 4:
        raise ValueError("Требуется не менее четырёх слоёв")
    # Число всех троек и число удвоенных троек должны быть целыми.
    if w % 3 == 2 or w * sizes.count(2) % 3:
        return ()
    # После удаления удвоенных троек и расщепления по циклам получаются
    # триангуляции. Для постоянной степени 3, 4, 5 их порядки кратны 4, 6, 6.
    simple = tuple(n for n in sizes if n > 2)
    if simple and simple[0] == simple[-1] and simple[0] <= 5:
        if w * len(simple) % (4 if simple[0] == 3 else 6):
            return ()
    if sizes in ((4, 4), (2, 2, 2, 5)):  # Обструкции при W=9 и W=12, см. доказательства.
        return ()
    if w > 45:  # Больше 4096 вершин цилиндра.
        return None
    if result := cyclic(sizes):
        return result
    if result := _tripling(sizes):
        return result
    if len(sizes) == 1:
        # Несколько разных порядков обхода выгоднее долгого поиска в одном поддереве.
        for seed in range(16):
            result = _search(sizes, max(1700, w * w), seed)
            if result is not None:
                return result
        return None
    return _search(sizes[::-1], 100_000 if w <= 12 else 3_000)


def _tripling(sizes):
    """Ищет тип меньшего порядка v для утроения до W=3v двумя латинскими квадратами."""
    v, rest = divmod(1 + sum(sizes), 3)
    if rest or v < 3 or v % 3 == 2:
        return None
    # Внешняя часть должна содержать q циклов длины 2v/q для некоторого q | v.
    # Две разные длины не могут дать по 2v вершин в одной окрестности из 3v−1.
    for q in range(1, v + 1):
        if v % q or sizes.count(2 * v // q) < q:
            continue
        pos = sizes.index(2 * v // q)
        inner = sizes[:pos] + sizes[pos + q :]
        base = ((0, 1, 2),) * 2 if v == 3 else design(tuple(2 * s for s in inner))
        if not base:
            return None
        triples = [(a + i, b + i, c + i) for i in (0, v, 2 * v) for a, b, c in base]
        for x in range(v):
            for y in range(v):
                for shift in (0, q):
                    triples.append((x, v + y, 2 * v + (shift - x - y) % v))
        return tuple(triples)
    return None


def _transitions(sizes):
    """Перечисляет в обратном порядке все разбиения целевых циклов на пути."""
    graph = {}

    def expand(paths, closed):
        state = paths, closed
        if state in graph:
            return graph[state]
        moves = graph[state] = {}
        # Разрез цикла на путь. Ключ (p, 0) означает замыкание пути длины p по вершинам.
        for p in set(closed):
            rest = list(closed)
            rest.remove(p)
            expand(tuple(sorted((*paths, p))), tuple(rest))[p, 0] = moves
        # Разрез пути на два меньших. Ключ (p, q) означает их соединение.
        for n in set(paths):
            rest = list(paths)
            rest.remove(n)
            for p in range(1, n // 2 + 1):
                q = n - p
                before = expand(tuple(sorted((*rest, p, q))), closed)
                before[p, q] = before[q, p] = moves
        return moves

    expand((), sizes)
    return graph[(1,) * sum(sizes), ()]


def _representatives(sizes, fixed):
    """По одному слою из каждой орбиты стабилизатора уже использованных меток T_0."""
    seen = set()
    result = 0
    start = 1
    for n in sizes:
        marks = [v for v in range(start, start + n) if fixed >> v & 1]
        if not marks:
            if n not in seen:
                result |= 1 << start
                seen.add(n)
        elif len(marks) == 1 or (len(marks) == 2 and 2 * (marks[1] - marks[0]) == n):
            # Отражение относительно отмеченной вершины сохраняет и противоположную ей.
            for i in range(1 + n // 2):
                result |= 1 << (start + (marks[0] - start + i) % n)
        else:
            result |= ((1 << n) - 1) << start
        start += n
    return result


def _search(sizes, limit, seed=0):
    """Обходит дерево троек до первого решения или заданного числа узлов."""
    w = 1 + sum(sizes)
    rng = Random(seed)
    # free[i] отмечает пары с i, которые ещё можно использовать. В каждой
    # незамкнутой компоненте T_i известны второй конец пути и число вершин.
    free = [((1 << w) - 1) ^ (1 << i) for i in range(w)]
    end = [list(range(w)) for _ in range(w)]
    size = [[1] * w for _ in range(w)]
    # Для малых задач храним все допустимые переходы, для больших достаточно
    # отсекать слишком длинные пути и проверять длину при замыкании каждого цикла.
    detailed = w <= 13 and len(sizes) > 1
    state = [_transitions(sizes) if detailed else tuple(sorted(sizes))] * w
    valid = [None] * w
    triples = []

    def update(i):
        """Для каждого конца пути определяет допустимых соседей в T_i."""
        by_size = {}
        for j in range(w):
            if free[i] >> j & 1:
                p = size[i][j]
                by_size[p] = by_size.get(p, 0) | (1 << j)
        options = [0] * w
        for p, mask in by_size.items():
            right = sum(group for q, group in by_size.items() if (p, q) in state[i])
            close = (p, 0) in state[i]
            while mask:
                j = (mask & -mask).bit_length() - 1
                mask &= mask - 1
                opposite = 1 << end[i][j]
                options[j] = right & ~((1 << j) | opposite)
                if close:
                    options[j] |= opposite
                if not options[j]:
                    return False
        valid[i] = options
        return True

    def add(a, b, c):
        """Замыкает цикл допустимой длины либо соединяет два пути в каждом из трёх T_i."""
        changes = []
        for i, j, k in ((a, b, c), (b, c, a), (c, a, b)):
            x, y = end[i][j], end[i][k]
            p, q = size[i][j], size[i][k]
            before = after = state[i]
            if detailed:
                after = before.get((p, 0 if j == y else q))
                if after is None:
                    return None
            elif j == y:
                if p not in before:
                    return None
                pos = before.index(p)
                after = before[:pos] + before[pos + 1 :]
            elif p + q > before[-1]:
                return None
            changes.append((i, j, k, x, y, p, q, free[i], valid[i], before, after))
        for i, j, k, x, y, p, q, _, _, _, after in changes:
            state[i] = after
            end[i][x], end[i][y] = y, x
            size[i][x] = size[i][y] = p + q
            if p > 1:
                free[i] ^= 1 << j
            if q > 1:
                free[i] ^= 1 << k
        triples.append(tuple(sorted((a, b, c))))
        return changes

    def undo(changes):
        triples.pop()
        for i, j, k, x, y, p, q, mask, options, before, _ in changes:
            free[i], valid[i], state[i] = mask, options, before
            end[i][x], end[i][y] = j, k
            size[i][x], size[i][y] = p, q

    def choices(fixed):
        """Выбирает пару с наименьшим числом доступных третьих слоёв."""
        best = w + 1
        for i, mask in enumerate(free):
            todo = mask & ~((2 << i) - 1)
            while todo:
                j = (todo & -todo).bit_length() - 1
                todo &= todo - 1
                if detailed:
                    options = valid[i][j] & valid[j][i]
                    check = options
                    while check:
                        k = (check & -check).bit_length() - 1
                        check &= check - 1
                        if not valid[k][i] >> j & 1:
                            options ^= 1 << k
                else:
                    options = mask & free[j]
                count = options.bit_count()
                if not count:
                    return iter(())
                if count < best:
                    best, a, b, possible = count, i, j, options
                    if detailed and best == 1:
                        return iter(((a, b, possible.bit_length() - 1),))
        if best > w:
            return None
        if detailed:
            possible &= _representatives(sizes, fixed | (1 << a) | (1 << b))
        order = [c for c in range(w) if possible >> c & 1]
        if not detailed:
            rng.shuffle(order)
            order.sort(key=lambda c: free[c].bit_count())
        return iter((a, b, c) for c in order)

    # Перестановка меток 1..W−1 переводит T_0 в этот представитель.
    start = 1
    for n in sizes:
        for i in range(n):
            if add(0, start + i, start + (i + 1) % n) is None:
                return ()
        start += n
    if detailed and not all(update(i) for i in range(w)):
        return ()

    # Явный стек. На каждой глубине хранится остаток альтернатив, журнал
    # для отмены тройки и множество уже индивидуализированных меток.
    stack = []
    back = None
    fixed = 0
    for _ in range(limit):
        options = choices(fixed)
        if options is None:
            return tuple(triples)
        stack.append((options, back, fixed))
        while stack:
            options, back, fixed = stack[-1]
            for triple in options:
                delta = add(*triple)
                if delta is None:
                    continue
                if detailed:
                    if not all(update(i) for i in triple):
                        undo(delta)
                        continue
                    fixed |= sum(1 << i for i in triple)
                back = delta
                break
            else:
                stack.pop()
                if back is not None:
                    undo(back)
                continue
            break
        else:
            return ()
    return None
