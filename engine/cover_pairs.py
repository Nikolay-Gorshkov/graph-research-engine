"""Достаточная конструкция диаметра два для трёх копий фиксированного основания."""


def find(adj):
    """Ищет инволюцию f, для которой вне её пар u~v или f(u)~f(v).

    @param adj Множества соседей простого неориентированного основания в порядке вершин.
    @return Кортеж образов с нулём или одной неподвижной точкой либо None без сертификата.
    """
    n = len(adj)
    all_vertices = (1 << n) - 1
    neighbors = [sum(1 << v for v in row) for row in adj]
    perm = [-1] * n
    budget = 1024
    allowed = [0] * n
    # Для пары a,b все несоседи a вне пары должны перейти в соседей b
    # вне пары. При смежных a,b из их степеней нужно вычесть по единице.
    for a in range(n):
        for b in range(a):
            linked = (neighbors[a] >> b) & 1
            if len(adj[a]) + len(adj[b]) >= n - 2 + 2 * linked:
                allowed[a] |= 1 << b
                allowed[b] |= 1 << a

    # При нечётном n фиктивная вершина n образует пару с неподвижной
    # точкой. Место этой пары выбирается наравне со всеми остальными.
    dummy = 1 << n if n % 2 else 0
    if dummy:
        fixed = 0
        for a in range(n):
            if 2 * len(adj[a]) >= n - 1:
                allowed[a] |= dummy
                fixed |= 1 << a
        allowed.append(fixed)

    def visit(free, masks):
        nonlocal budget
        budget -= 1
        if not free:
            return tuple(perm)
        # Выбираем вершину с наименьшим числом доступных партнёров.
        best = n + 2
        pending = free
        while pending:
            x = (pending & -pending).bit_length() - 1
            pending &= pending - 1
            options = masks[x] & free
            if not options:
                return None
            if options.bit_count() < best:
                a, choices, best = x, options, options.bit_count()
        while choices and budget:
            # Сначала пробуем несмежные концы, сохраняя обе степени для внешних пар.
            subset = choices
            if a < n:
                subset = (choices & ~neighbors[a]) or choices
            bit = subset & -subset
            choices ^= bit
            b = bit.bit_length() - 1
            rest = free ^ bit ^ (1 << a)
            child = masks.copy()
            # Для следующей пары x,y одновременно нужны a~x или b~y,
            # а также b~x или a~y. Обновляются обе стороны отношения.
            if n in (a, b):
                fixed = min(a, b)
                perm[fixed] = fixed
                constraints = ((fixed, fixed),)
            else:
                perm[a], perm[b] = b, a
                constraints = ((a, b), (b, a))
                if rest & dummy:
                    # Неподвижная точка обязана быть смежна хотя бы с одним из a,b.
                    child[n] &= neighbors[a] | neighbors[b]
            for u, v in constraints:
                missing = rest & all_vertices & ~neighbors[u]
                while missing:
                    x = (missing & -missing).bit_length() - 1
                    missing &= missing - 1
                    child[x] &= neighbors[v] | (dummy if neighbors[v] >> x & 1 else 0)
            result = visit(rest, child)
            if result is not None:
                return result
        return None

    return visit(all_vertices | dummy, allowed)


def cyclic(adj, budget=2048):
    """Ищет одну перестановку для A→B→C→A при W=3, L=2 и D(H)=2.

    Цели в следующем слое из i образуют замкнутую окрестность p(i),
    образы соседей i и одну вершину p⁻²(i) через третий слой.
    Все недостающие среди занятых номеров обязаны совпадать с p⁻²(i),
    так как ни одна будущая ветвь не изменит их прообразы. На листе
    проверка достаточна, обратные пути существуют по неориентированности.
    Возвращает рёбра или None без вывода об оптимуме.
    """
    n = len(adj)
    closed = [(1 << i) | sum(1 << v for v in row) for i, row in enumerate(adj)]
    perm, inverse, image = [-1] * n, [-1] * n, [0] * n

    def compatible(count, used):
        for i in range(count):
            missing = used & ~(closed[perm[i]] | image[i])
            if not missing:
                continue
            if missing & (missing - 1):
                return False
            y = missing.bit_length() - 1
            # Для единственной оставшейся цели y необходимо p(p(y))=i.
            if perm[y] != -1:
                if inverse[i] != -1 and inverse[i] != perm[y]:
                    return False
                if perm[perm[y]] not in (-1, i):
                    return False
            elif inverse[i] != -1 and inverse[inverse[i]] != -1:
                return False
        return True

    def visit(i, used):
        nonlocal budget
        if i == n:
            return tuple((a * n + x, ((a + 1) % 3) * n + y) for a in range(3) for x, y in enumerate(perm))
        choices = ((1 << n) - 1) ^ used
        while choices and budget > 0:
            budget -= 1
            bit = choices & -choices
            choices ^= bit
            j = bit.bit_length() - 1
            perm[i], inverse[j] = j, i
            for u in adj[i]:
                image[u] |= bit
            if compatible(i + 1, used | bit):
                result = visit(i + 1, used | bit)
                if result:
                    return result
            for u in adj[i]:
                image[u] ^= bit
            perm[i] = inverse[j] = -1
        return None

    return visit(0, 0)
