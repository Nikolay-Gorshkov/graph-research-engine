"""Проверка полного списка рёбер и точный диаметр без обращения к решателю."""

from .free_model import Spec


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


def check_graph(p: Spec, edges: list[tuple[int, int]]) -> int:
    """Проверить свидетельство, включая циклы, и вернуть его диаметр.

    Номер вершины равен (цилиндр * W + слой) * N + позиция, нумерация с нуля.
    Пары из JSON допустимы в любом направлении. Копии сравниваются по заданным
    локальным номерам. Оптимальность оснований не требуется.
    """
    size = p.size
    if not isinstance(edges, (list, tuple)) or 2 * len(edges) != size * p.degree:
        raise ValueError("Неверное число рёбер в полном свидетельстве")
    adj = [0] * size
    for edge in edges:
        if not isinstance(edge, (tuple, list)) or len(edge) != 2:
            raise ValueError("Ребро должно быть парой номеров вершин")
        u, v = edge
        if type(u) is not int or type(v) is not int or not (0 <= u < size and 0 <= v < size):
            raise ValueError("Ожидались целые номера вершин от 0 до " + str(size - 1))
        if u == v:
            raise ValueError(f"Петля в вершине {u}")
        if adj[u] & (1 << v):
            raise ValueError(f"Повтор ребра ({u}, {v})")
        adj[u] |= 1 << v
        adj[v] |= 1 << u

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
    all_vertices = (1 << size) - 1
    return max(_eccentricity(adj, u, all_vertices) for u in range(size))
