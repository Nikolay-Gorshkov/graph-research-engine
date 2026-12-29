"""Конечный поиск свободного минимума при недоступности SAT.

На каждом уровне перебирается один размеченный набор добавочных рёбер.
Все копии получают один и тот же набор, а диаметры оснований не ограничены.
Поиск экспоненциальный. До проверки свидетеля память O(V + E) для итогового
графа, без каталога оснований, рекурсии по вершинам и ограничений на размер
формулы. При прерывании исчерпание вариантов не утверждается.
"""

from collections.abc import Iterable, Iterator
from time import monotonic

from .free_model import Spec
from .free_witness import check_graph

_Edges = list[tuple[int, int]]


def _poll(deadline: float | None) -> None:
    if deadline is not None and monotonic() >= deadline:
        raise TimeoutError


def _joinable(edges: _Edges, width: int, slots: list[int]) -> bool:
    """Разрешим всем копиям со свободными местами соединиться между собой.

    Если даже после такого стягивания граф копий несвязен, ветвь закрыта.
    Когда мест не осталось, это точная проверка связности, поскольку каждая
    копия уже связна. Проверять достаточно при обнулении очередной квоты.
    """
    hub = next((i for i, count in enumerate(slots) if count), 0)
    parent = [hub if count else i for i, count in enumerate(slots)]

    def root(i: int) -> int:
        while parent[i] != i:
            parent[i] = parent[parent[i]]
            i = parent[i]
        return i

    for u, v in edges:
        parent[root(u // width)] = root(v // width)
    return all(root(i) == root(0) for i in range(1, len(slots)))


def _start(u: int, width: int) -> int:
    # При width=0 разрешены только хорды. Иначе пропускаем текущую копию.
    return (u // width + 1) * width if width else u + 2


def _stop(u: int, width: int, order: int) -> int:
    # Замыкающее ребро цикла уже есть в основании.
    return order - int(not width and u == 0)


def _complement(edges: _Edges, order: int, width: int, deadline: float | None) -> _Edges:
    """Дополнение в разрешённых парах, а не во всём полном графе."""
    skip = iter(edges)
    omitted = next(skip, None)
    answer = []
    for u in range(order):
        _poll(deadline)
        for v in range(_start(u, width), _stop(u, width, order)):
            if (u, v) == omitted:
                omitted = next(skip, None)
            else:
                answer.append((u, v))
    return answer


def _factors(order: int, width: int, quota: int, deadline: float | None) -> Iterator[_Edges]:
    """Все регулярные дополнения с заданной квотой и связным результатом.

    width=0 задаёт хорды цикла. При width>0 это размер связной копии.
    Вершину u с наименьшим незаполненным номером можно дополнить лишь
    соседями v>u. Перебираем их строго по возрастанию. Поэтому каждому
    допустимому множеству соответствует ровно один путь по стеку edges.
    При возврате восстанавливаем обе квоты и продолжаем после последнего v.
    """
    _poll(deadline)
    capacity = order - (width or 3)
    if quota < 0 or quota > capacity or order * quota % 2 or (width and not quota):
        return
    dense = 2 * quota > capacity
    degree = capacity - quota if dense else quota
    need = [degree] * order
    slots = [degree * width] * (order // width) if width else []
    # При плотной квоте любая компонента содержит не менее 1+quota/width
    # копий, то есть больше половины. При двух или трёх копиях и положительной
    # квоте изолированная копия также невозможна.
    test_components = len(slots) > 3 and not dense
    pairs = order * degree // 2
    edges: _Edges = []
    u = 0
    v = _start(0, width)
    while True:
        _poll(deadline)
        if len(edges) == pairs:
            yield _complement(edges, order, width, deadline) if dense else edges.copy()
        else:
            while not need[u]:
                u += 1
                v = _start(u, width)
            last = _stop(u, width, order) - need[u]
            while v <= last and not need[v]:
                v += 1
            if v <= last:
                edges.append((u, v))
                need[u] -= 1
                need[v] -= 1
                possible = True
                if width:
                    left, right = u // width, v // width
                    slots[left] -= 1
                    slots[right] -= 1
                    # Каждое оставшееся ребро расходует не более одного
                    # места данной копии, включая перебор пропущенных рёбер.
                    possible = max(slots) <= pairs - len(edges)
                    if possible and test_components and not (slots[left] and slots[right]):
                        possible = _joinable(edges, width, slots)
                if possible:
                    v += 1
                    continue
        if not edges:
            return
        u, v = edges.pop()
        need[u] += 1
        need[v] += 1
        if width:
            slots[u // width] += 1
            slots[v // width] += 1
        v += 1


def _extend(
    bases: Iterable[_Edges], width: int, copies: int, quota: int, deadline: float | None
) -> Iterator[_Edges]:
    for base in bases:
        repeated = []
        for offset in range(0, copies * width, width):
            _poll(deadline)
            repeated.extend((u + offset, v + offset) for u, v in base)
        for links in _factors(copies * width, width, quota, deadline):
            yield repeated + links


def _graphs(p: Spec, deadline: float | None) -> Iterator[_Edges]:
    """Составляем генераторы по уровням без материализации их произведения."""
    _poll(deadline)
    cycle = [(i, i + 1) for i in range(p.n - 1)] + [(0, p.n - 1)]
    graphs = (cycle + chords for chords in _factors(p.n, 0, p.k - 2, deadline))
    if p.stage >= 2:
        graphs = _extend(graphs, p.n, p.w, p.l, deadline)
    if p.stage == 3:
        graphs = _extend(graphs, p.n * p.w, p.c, p.m, deadline)
    yield from graphs


def _enough_walks(p: Spec, target: int) -> bool:
    """Считаем маршруты без немедленного возврата, покидающие основание.

    Из всех маршрутов данной длины вычитаем маршруты без внешнего ребра.
    До каждой вершины вне основания нужен хотя бы один оставшийся маршрут.
    Для всех вершин одновременно проверяем также обычную оценку Мура.
    Для колеса основание в этой оценке состоит из одной начальной вершины.
    """
    width, degree = 1, 0
    if p.stage == 2:
        width, degree = p.n, p.k
    if p.stage == 3:
        width, degree = p.n * p.w, p.k + p.l
    total, internal = p.degree, degree
    left, outside = p.size - 1, p.size - width
    for _ in range(target):
        left -= total
        outside -= total - internal
        if left <= 0 and outside <= 0:
            return True
        total *= p.degree - 1
        internal *= degree - 1
    return False


def _reaches(order: int, edges: _Edges, target: int, deadline: float | None) -> bool:
    """Отсекаем граф при первом источнике с неполным шаром заданного радиуса."""
    if target >= order - 1:
        return True  # Связность уже проверена при построении.
    adj = [[] for _ in range(order)]
    for u, v in edges:
        adj[u].append(v)
        adj[v].append(u)
    visited = [-1] * order
    for source in range(order):
        _poll(deadline)
        visited[source] = source
        queue = [source]
        first = 0
        for _ in range(target):
            last = len(queue)
            for i in range(first, last):
                for v in adj[queue[i]]:
                    if visited[v] != source:
                        queue.append(v)
                        visited[v] = source
            if len(queue) == order:
                break
            first = last
        else:
            return False
    return True


def decide(p: Spec, target: int, deadline: float | None) -> tuple[str, _Edges | None, str]:
    """Проверяет существование графа диаметра не более target для корректной Spec."""
    checked = 0
    try:
        _poll(deadline)
        if not _enough_walks(p, target):
            return "UNSAT", None, "Недостаточно маршрутов без немедленного возврата"
        for edges in _graphs(p, deadline):
            checked += 1
            if _reaches(p.size, edges, target, deadline):
                _poll(deadline)
                diameter = check_graph(p, edges)
                _poll(deadline)
                if diameter > target:
                    raise RuntimeError("Независимая проверка опровергла найденный диаметр")
                return "SAT", edges, f"Найден граф диаметра {diameter} за {checked} проверок"
        _poll(deadline)
    except TimeoutError:
        return "UNKNOWN", None, f"Истёк срок перебора, рассмотрено графов {checked}"
    return "UNSAT", None, f"Перебор завершён, проверено графов {checked}"
