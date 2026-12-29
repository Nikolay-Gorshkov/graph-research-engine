"""Два слоя с общим гамильтоновым основанием. Критерий Q=2 при L=1.

Необходимость N ≤ 2K+1 следует из подсчёта целей в другом слое.
Достаточно построить регулярный граф G степени N−1−K, который перестановка
p вкладывает в его дополнение H. Тогда из i доступны p(i) и все остальные
номера через один внутренний шаг, до или после перехода. H неполно
и имеет диаметр два, так как у несмежных вершин 2K>N−2 соседей с повторами.
Полное основание в GRE обрабатывается отдельно.

В G начинаем с максимально допустимой степени. На четвёрках p вращает
номер, последние 0…3 точки p фиксирует. Между двумя четвёрками выбираем
по две связи на вершину, в зависимости от чётности номера первого конца.
Сдвиг обоих концов сохраняет разность и меняет чётность, так что G и p(G)
не пересекаются. Внутренние и оставшиеся связи также разделены p.
Если N=4r+s, общая степень равна 2r−1 при s=0 и 2r иначе.

Уменьшаем степень, сохраняя отсутствие пересечений. При s=0 снимаем
одно совершенное паросочетание, при s=2 и нечётной требуемой степени
снимаем два чередующихся паросочетания указанного цикла. Одно из снятых
паросочетаний возвращаем для нечётного ответа. Любую оставшуюся чётную
степень получаем ориентацией эйлеровых обходов и выделением регулярного
двудольного фактора. Совершенное паросочетание на нечётном шаге существует
по теореме Холла. Чётная степень делится пополам чередованием рёбер.

Связь с известными задачами о самодополнительности при N=4r+1
и почти самодополнительности при чётном N см. в docs/bounds.md.
"""

from collections import deque
from functools import lru_cache

from .three_dense import _cycle


def _orient(adj):
    """Разбивает рёбра на замкнутые обходы, поровну направляя их в каждую вершину и из неё."""
    outgoing = [0] * len(adj)
    for start in range(len(adj)):
        u = start
        while adj[u]:
            # У всех вершин чётная степень. Застрять можно лишь в начале обхода.
            edge = adj[u] & -adj[u]
            outgoing[u] |= edge
            adj[u] ^= edge
            v = edge.bit_length() - 1
            adj[v] ^= 1 << u
            u = v
    return outgoing


def _half(rows):
    """Делит регулярный двудольный граф чётной степени на две равные части."""
    n = len(rows)
    columns = [0] * n
    for i, mask in enumerate(rows):
        while mask:
            edge = mask & -mask
            columns[edge.bit_length() - 1] |= 1 << i
            mask ^= edge
    half = [0] * n
    rest = rows.copy()
    # Замкнутые обходы двудольного графа имеют чётную длину. Берём рёбра
    # слева направо, обратные оставляем для второй части.
    for i in range(n):
        while rest[i]:
            bit = rest[i] & -rest[i]
            j = bit.bit_length() - 1
            rest[i] ^= bit
            columns[j] ^= 1 << i
            half[i] |= bit
            back = columns[j] & -columns[j]
            i = back.bit_length() - 1
            columns[j] ^= back
            rest[i] ^= bit
    return half


def _matching(rows):
    """Совершенное паросочетание регулярного двудольного графа по увеличивающим путям."""
    n = len(rows)
    mate = [-1] * n
    owner = [-1] * n
    previous = [-1] * n
    free = (1 << n) - 1
    for root in range(n):
        unseen = (1 << n) - 1
        queue = deque([root])
        while queue:
            i = queue.popleft()
            candidates = rows[i] & unseen
            if ends := candidates & free:
                bit = ends & -ends
                free ^= bit
                j = bit.bit_length() - 1
                previous[j] = i
                while j != -1:
                    i = previous[j]
                    owner[j] = i
                    mate[i], j = j, mate[i]
                break
            unseen ^= candidates
            while candidates:
                bit = candidates & -candidates
                j = bit.bit_length() - 1
                candidates ^= bit
                previous[j] = i
                queue.append(owner[j])
        else:
            raise AssertionError("Нарушено условие Холла для регулярного двудольного графа")
    return [1 << j for j in mate]


def _factor(adj, degree):
    """Выделяет фактор чётной степени из чётно-регулярного графа на битовых строках."""
    n = len(adj)
    d = adj[0].bit_count()
    if not degree:
        return [0] * n
    if degree == d:
        return adj
    if degree % 2 or d % 2 or not 0 < degree < d:
        raise ValueError("Невозможная степень фактора")
    # Ориентированное ребро i→j соединяет левую копию i с правой копией j.
    # В каждой доле степень d/2. Выбор k рёбер при каждой копии вершины
    # даёт ровно 2k различных исходных рёбер в ней.
    rows = _orient(adj)
    chosen = [0] * n
    remaining, need = d // 2, degree // 2
    while need:
        if remaining == need:
            part = rows
            size = remaining
        elif remaining % 2:
            # По Холлу фактор степени один существует. Его удаление делает степень чётной.
            part = _matching(rows)
            size = 1
        else:
            part = _half(rows)
            size = remaining // 2
            if need < size:
                rows, remaining = part, size
                continue
        for i in range(n):
            chosen[i] |= part[i]
            rows[i] ^= part[i]
        need -= size
        remaining -= size

    # Возвращаем симметричные списки, обходя только выбранные дуги.
    result = chosen.copy()
    for i, row in enumerate(chosen):
        while row:
            bit = row & -row
            row ^= bit
            result[bit.bit_length() - 1] |= 1 << i
    return result


def _packing(n, d):
    """Строит дополнение и перекладывающую его перестановку по блокам из четырёх."""
    r, s = divmod(n, 4)
    end = 4 * r
    p = [i - i % 4 + (i + 1) % 4 if i < end else i for i in range(n)]
    adj = [0] * n

    def add(u, v):
        adj[u] |= 1 << v
        adj[v] |= 1 << u

    for a in range(0, end, 4):
        for b in range(a + 4, end, 4):
            for i in range(4):
                first = i + 2 * (i % 2)
                add(a + i, b + first % 4)
                add(a + i, b + (first + 1) % 4)
        if s != 3:
            add(a, a + 1)
            add(a + 2, a + 3)
        if s in (1, 3):
            add(a + 1, a + 3)
        for t in range(s):
            add(a + t % 2, end + t)
            add(a + 2 + t % 2, end + t)
    # При s=1 это цикл в G. При s=2 добавляется второй исключительный
    # номер между последними вершинами с остатками 1 и 3.
    cycle = None
    if s in (1, 2):
        seq = [end] + [4 * i + j for i in range(r) for j in (0, 1)]
        if s == 2:
            seq.append(end + 1)
        seq.extend(4 * i + j for i in reversed(range(r)) for j in (3, 2))
        if s == 1:
            # При максимальной степени p(G) совпадает с H, при меньшей
            # он остаётся подграфом H. Порог Дирака здесь не требуется.
            cycle = [p[v] for v in seq]

    reserved = [0] * n
    if s == 0 or (s == 2 and d % 2):
        if s == 0:
            pairs = [(i, i + 1) for i in range(0, n, 2)]
        else:
            pairs = [(seq[i], seq[(i + 1) % n]) for i in range(n)]
        for idx, (u, v) in enumerate(pairs):
            adj[u] ^= 1 << v
            adj[v] ^= 1 << u
            if d % 2 and (s == 0 or not idx % 2):
                reserved[u] = 1 << v
                reserved[v] = 1 << u
    rows = _factor(adj, d - d % 2)
    return [a | b for a, b in zip(rows, reserved, strict=True)], p, cycle


def applies(n, k, w, l):
    """Проверяет область, оставляя неявные каталоги штатному коду."""
    return w == 2 and k < n - 1 and n <= 2 * k + 1 and 1 <= l < n - 1


def candidate(n, k, l=1):
    """Выдаёт одно оптимальное колесо с переходами при 2K≥N−1."""
    if n < 4 or not 3 <= k < n - 1 or n * k % 2 or n > 2 * k + 1 or not 1 <= l <= n:
        return None
    rows, p, order = _packing(n, n - 1 - k)
    if order is None:
        # В остальных трёх классах K≥N/2, подходит алгоритм Дирака.
        matrix = [bytearray((row >> i) & 1 for i in range(n)) for row in rows]
        order = _cycle(matrix)
    pos = [0] * n
    for i, v in enumerate(order):
        pos[v] = i
    h = tuple(
        (i, j)
        for i, u in enumerate(order)
        for j in range(i + 2, n - int(i == 0))
        if not (rows[u] >> order[j]) & 1
    )
    # Вторая координата базовой биекции допускает ещё N−1 различных
    # циклических сдвигов. Добавление рёбер не увеличит диаметр.
    e = tuple((i, n + (pos[p[u]] + s) % n) for i, u in enumerate(order) for s in range(l))
    return h, e


def _bits(mask):
    while mask:
        bit = mask & -mask
        mask ^= bit
        yield bit.bit_length() - 1


def _switch(holes):
    """Перестановки двух образов по аргументу Зауэра и Спенсера.

    Для конфликтующего ребра uv запрещаем менять u с v. Ещё запрещены
    w, для которых p(w) смежна в дополнении с образом соседа u либо
    сосед w переходит в соседа p(u). Каждый список содержит u и имеет
    размер ≤d². Для N>2d² найдётся обмен, устраняющий как минимум uv.
    Вне этой области неудача не даёт отрицательного заключения.
    """
    n = len(holes)
    p = list(range(n))
    back = list(range(n))
    full = (1 << n) - 1
    for u, row in enumerate(holes):
        for v in _bits(row & ((1 << u) - 1)):
            if not (holes[p[u]] >> p[v]) & 1:
                continue
            banned = 1 << v
            blocked = 0
            for z in _bits(row):
                blocked |= holes[p[z]]
            for z in _bits(blocked):
                banned |= 1 << back[z]
            for z in _bits(holes[p[u]]):
                banned |= holes[back[z]]
            options = full ^ banned
            if not options:
                return None
            w = (options & -options).bit_length() - 1
            p[u], p[w] = p[w], p[u]
            back[p[u]], back[p[w]] = u, w
    return tuple(p)


def fixed(adj):
    """Упаковка дополнения H для одного перехода между двумя слоями.

    Два означает наличие биекции, переводящей все несмежные пары в
    смежные при D(H)=2. Возвращает биекцию, () при доказанном отказе
    или None при исчерпании бюджета без вывода.
    """
    n = len(adj)
    d = n - 1 - len(adj[0])
    if 2 * d >= n:
        return ()
    # За пределами гарантии также пробуем быстрые обмены на средних
    # порядках. Точный поиск по-прежнему ограничен 40 вершинами.
    if n > 256 and 2 * d * d >= n:
        return None
    return _fixed(tuple(sum(1 << j for j in row) for row in adj))


@lru_cache(maxsize=128)
def _fixed(rows, budget=2048):
    n = len(rows)
    full = (1 << n) - 1
    holes = [full ^ (1 << i) ^ row for i, row in enumerate(rows)]
    switched = _switch(holes)
    if switched is not None or n > 40:
        return switched
    tight = 2 * rows[0].bit_count() == n - 1
    perm = [-1] * n
    choices = [full] * n
    if tight:
        # Изоморфизм дополнения и H сохраняет число треугольников через вершину.
        def signature(graph, i):
            return sum((graph[i] & graph[j]).bit_count() for j in _bits(graph[i]))

        target = [signature(rows, j) for j in range(n)]
        for i in range(n):
            value = signature(holes, i)
            choices[i] = sum(1 << j for j, v in enumerate(target) if v == value)

    def visit(free, masks):
        nonlocal budget
        if not free:
            return tuple(perm)
        if budget <= 0:
            return None
        budget -= 1
        u = min(_bits(free), key=lambda i: masks[i].bit_count())
        rest = free ^ (1 << u)
        for v in _bits(masks[u]):
            updated = masks.copy()
            possible = 0
            for x in _bits(rest):
                mask = masks[x] & ~(1 << v)
                if (holes[u] >> x) & 1:
                    mask &= rows[v]
                elif tight:
                    mask &= holes[v]
                if not mask:
                    break
                updated[x] = mask
                possible |= mask
            else:
                if possible.bit_count() < rest.bit_count():
                    continue
                perm[u] = v
                found = visit(rest, updated)
                if found != ():
                    return found
        return ()

    return visit(full, choices)
