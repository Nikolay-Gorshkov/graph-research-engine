"""Проверка полного списка рёбер и точный диаметр без обращения к решателю."""

from .free_model import Spec

try:
    from ._native import free_diameter as _native_diameter
except ImportError:
    _native_diameter = None

try:
    from ._native import free_construction as _native_construction
except ImportError:
    _native_construction = None


def direct_diameter(p: Spec, *, recursive=False):
    """Диаметр заданной конструкции. Ноль означает, что оценки нет.

    Варианты 0, 1 и 2 соответствуют layer_edges, block_template и
    recursive_edges. Измеряем тот же граф без большого списка пар в Python.
    """
    if p.stage == 1 or p.size > 128:
        return 0
    if _native_construction is not None:
        kind = 2 if recursive else p.stage - 2
        d = _native_construction(p.n, p.k, p.w, p.l, p.c, p.m, kind)
        if kind == 1 and d > 3:
            return 0
        return d
    if recursive:
        from .free_block import recursive_edges

        return check_graph(p, recursive_edges(p))
    if p.stage == 2:
        from .free_layers import layer_edges

        edges = layer_edges(p)
        return 0 if edges is None else check_graph(p, edges)
    from .free_block import _template

    result = _template(p)
    return 0 if result is None else result[0]


def _eccentricity(adj: list[int], start: int, mask: int) -> int:
    """Поиск в ширину в подграфе на вершинах mask."""
    frontier = 1 << start
    missing = mask ^ frontier
    depth = 0
    while missing:
        depth += 1
        following = 0
        while frontier:
            bit = frontier & -frontier
            frontier ^= bit
            following |= adj[bit.bit_length() - 1]
            if following & missing == missing:
                return depth
        frontier = following & missing
        if not frontier:
            if mask.bit_count() < len(adj):
                raise ValueError("Цилиндр не связен без межцилиндровых рёбер")
            raise ValueError("Граф не связен")
        missing ^= frontier
    return depth


def _diameter(adj: list[int], neighbors: list[list[int]]) -> int:
    """Одновременный поиск в ширину из всех вершин по битовым маскам."""
    size = len(adj)
    full = (1 << size) - 1
    degree = adj[0].bit_count()
    # Регулярность уже проверена. У двух несмежных вершин суммарно
    # 2*degree соседей среди size-2 вершин, общая вершина неизбежна.
    if 2 * degree > size - 2:
        return 1 if degree == size - 1 else 2

    # Если сдвиг на единицу сохраняет все строки смежности, это
    # автоморфизм с одной орбитой. Тогда достаточно одного обхода.
    if all(((adj[i - 1] << 1) & full) | (adj[i - 1] >> (size - 1)) == row for i, row in enumerate(adj)):
        return _eccentricity(adj, 0, full)

    # Шар радиуса r+1 получается объединением шара радиуса r самой
    # вершины и таких же шаров её соседей. Все чтения из старого слоя.
    balls = [row | (1 << i) for i, row in enumerate(adj)]
    depth = 1
    while True:
        depth += 1
        following = balls.copy()
        complete = True
        for i, ball in enumerate(balls):
            if ball == full:
                continue
            for v in neighbors[i]:
                ball |= balls[v]
                if ball == full:
                    break
            else:
                complete = False
            following[i] = ball
        if complete:
            return depth
        if following == balls:
            raise ValueError("Граф не связен")
        balls = following


def check_graph(p: Spec, edges: list[tuple[int, int]]) -> int:
    """Проверить свидетельство, включая циклы, и вернуть его диаметр.

    Номер вершины равен (цилиндр * W + слой) * N + позиция, нумерация с нуля.
    Пары из JSON допустимы в любом направлении. Копии сравниваются по заданным
    локальным номерам. Оптимальность оснований не требуется.
    """
    size = p.size
    if not isinstance(edges, (list, tuple)) or 2 * len(edges) != size * p.degree:
        raise ValueError("Неверное число рёбер в полном свидетельстве")
    if _native_diameter is not None and size <= 4096:
        d = _native_diameter(p.n, p.k, p.w, p.l, p.c, p.m, edges)
        if d:
            return d
    # При неподдерживаемом формате или ошибке даём диагностику по
    # исходным рёбрам. Оба пути заново проверяют структуру и расстояния.
    return _python_diameter(p, edges)


def _python_diameter(p, edges):
    size = p.size
    # Для плотных списков дешевле поставить каждый бит в отдельном байте
    # и преобразовать строку в целое один раз. Для разреженных и крупных
    # графов сразу строим упакованные маски, без матрицы из size² байтов.
    dense = size <= 4096 and 32 * p.degree >= size
    rows = [bytearray(b"0") * size for _ in range(size)] if dense else []
    adj = [0] * size
    neighbors = [[] for _ in range(size)] if 2 * p.degree <= size - 2 else []
    one = ord("1")
    for edge in edges:
        if not isinstance(edge, (tuple, list)) or len(edge) != 2:
            raise ValueError("Ребро должно быть парой номеров вершин")
        u, v = edge
        if type(u) is not int or type(v) is not int or not (0 <= u < size and 0 <= v < size):
            raise ValueError("Ожидались целые номера вершин от 0 до " + str(size - 1))
        if u == v:
            raise ValueError(f"Петля в вершине {u}")
        if dense:
            if rows[u][v] == one:
                raise ValueError(f"Повтор ребра ({u}, {v})")
            rows[u][v] = rows[v][u] = one
        else:
            bit = 1 << v
            if adj[u] & bit:
                raise ValueError(f"Повтор ребра ({u}, {v})")
            adj[u] |= bit
            adj[v] |= 1 << u
        if neighbors:
            neighbors[u].append(v)
            neighbors[v].append(u)
    if dense:
        adj = [int(row[::-1], 2) for row in rows]

    span = p.n * p.w
    wheel_mask = (1 << p.n) - 1
    cylinder_mask = (1 << span) - 1
    for u, row in enumerate(adj):
        i = u % p.n
        j = u % span
        wheel = (row >> (u - i)) & wheel_mask
        cylinder = (row >> (u - j)) & cylinder_mask
        if not wheel & (1 << ((i + 1) % p.n)):
            raise ValueError(f"Нет следующего ребра цикла из вершины {u}")
        k = wheel.bit_count()
        l = cylinder.bit_count() - k
        m = row.bit_count() - k - l
        if (k, l, m) != (p.k, p.l, p.m):
            raise ValueError(f"Нарушены квоты в вершине {u}, получено {(k, l, m)}")
        if wheel != adj[i] & wheel_mask:
            raise ValueError(f"Колесо {u // p.n} отличается от первого")
        if cylinder != adj[j] & cylinder_mask:
            raise ValueError(f"Цилиндр {u // span} отличается от первого")

    # Цикл связывает каждое колесо. После проверки совпадения всех копий
    # достаточно проверить связность первого цилиндра без внешних рёбер.
    if p.c > 1:
        _eccentricity(adj, 0, cylinder_mask)
    return _diameter(adj, neighbors)
