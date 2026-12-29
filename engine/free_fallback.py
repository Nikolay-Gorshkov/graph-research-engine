"""Конечный поиск свободного минимума при недоступности SAT.

На каждом уровне перебирается один размеченный набор добавочных рёбер.
Все копии получают один и тот же набор, а диаметры оснований не ограничены.
Поиск экспоненциальный. До проверки свидетеля память O(V + E) для итогового
графа, без каталога оснований, рекурсии по вершинам и ограничений на размер
формулы. При прерывании исчерпание вариантов не утверждается.
"""

from collections.abc import Iterable, Iterator
from itertools import permutations
from sys import maxsize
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
            if deadline is not None and not v % 1024:
                _poll(deadline)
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
    if order == 2 * width and degree == 1:
        # Паросочетание или его дополнение. Сохраняем лексикографический порядок.
        for image in permutations(range(width, order)):
            _poll(deadline)
            matching = list(enumerate(image))
            yield _complement(matching, order, width, deadline) if dense else matching
        return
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
                    remaining = pairs - len(edges)
                    possible = remaining >= degree * width or max(slots) <= remaining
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
    cycle = []
    for start in range(0, p.n - 1, 1024):
        _poll(deadline)
        cycle.extend((i, i + 1) for i in range(start, min(start + 1024, p.n - 1)))
    cycle.append((0, p.n - 1))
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


def _timed_edges(edges: _Edges, deadline: float) -> Iterator[tuple[int, int]]:
    for start in range(0, len(edges), 1024):
        _poll(deadline)
        yield from edges[start : start + 1024]


def _reaches(order: int, edges: _Edges, target: int, deadline: float | None) -> bool:
    """Отсекаем граф при первом источнике с неполным шаром заданного радиуса."""
    if target >= order - 1:
        return True  # Связность уже проверена при построении.
    adj = [[] for _ in range(order)]
    pairs = _timed_edges(edges, deadline) if deadline is not None and len(edges) > 1024 else edges
    for u, v in pairs:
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


def _partners(size: int, base: _Edges, deadline: float | None) -> _Edges | None:
    """Две копии, один партнёр, диаметр два (§4.4).

    Через единственное паросочетание за два шага меняем копию ровно
    один раз. Поэтому для x≠y либо x смежна с y, либо их партнёры
    смежны. Это и достаточно: из x до образа y ходим через y или
    через образ x. Условие _enough_walks даёт size≤2*deg(base)+1,
    поэтому внутри каждой копии несмежная пара уже имеет общего соседа.

    Назначаем образы по одному. Пересечение окрестностей проверяет ровно
    ограничения от уже назначенных несоседей. В порядке выбора следующей
    вершины предпочитаем наибольшее число таких ограничений. Стек хранит
    все ещё неиспытанные возможности, симметрия образов не предполагается.
    Память O(size²) бит для масок, при указанной степени это O(E).
    """
    adj = [0] * size
    for i, (x, y) in enumerate(base):
        if not i % 1024:
            _poll(deadline)
        adj[x] |= 1 << y
        adj[y] |= 1 << x

    sequence = []
    previous = [0] * size
    placed = 0
    left = list(range(size))
    while left:
        _poll(deadline)
        x = max(left, key=lambda u: (placed & ~adj[u]).bit_count())
        left.remove(x)
        previous[x] = placed & ~adj[x]
        placed |= 1 << x
        sequence.append(x)

    images = [0] * size
    free = (1 << size) - 1
    stack = []
    while free:
        _poll(deadline)
        x = sequence[len(stack)]
        allowed = free
        pending = previous[x]
        while pending and allowed:
            bit = pending & -pending
            pending ^= bit
            allowed &= adj[images[bit.bit_length() - 1]]
        while not allowed:
            if not stack:
                return None
            allowed = stack.pop()
            x = sequence[len(stack)]
            free |= 1 << images[x]
        bit = allowed & -allowed
        stack.append(allowed ^ bit)
        images[x] = bit.bit_length() - 1
        free ^= bit

    return base + [(x + size, y + size) for x, y in base] + [(x, y + size) for x, y in enumerate(images)]


def _packing_candidates(p: Spec, deadline: float | None) -> Iterator[_Edges]:
    """Достаточно одного допустимого паросочетания для каждого основания."""
    base = Spec(p.n, p.k) if p.stage == 2 else Spec(p.n, p.k, p.w, p.l)
    for graph in _graphs(base, deadline):
        answer = _partners(base.size, graph, deadline)
        if answer is not None:
            yield answer
        # Две клики с паросочетанием между ними или его дополнением
        # дают один тип основания. Перестановка второй клики переводит
        # любое такое соединение в первое. На обеих копиях она одинакова,
        # а паросочетание между копиями при перенумерации остаётся произвольным.
        if base.w == 2 and base.k == base.n - 1 and base.l in (1, base.n - 1):
            return


def decide(p: Spec, target: int, deadline: float | None) -> tuple[str, _Edges | None, str]:
    """Проверяет существование графа диаметра не более target для корректной Spec."""
    checked = 0
    try:
        _poll(deadline)
        enough = _enough_walks(p, target)
        _poll(deadline)
        if not enough:
            return "UNSAT", None, "Недостаточно маршрутов без немедленного возврата"
        # Даже список рёбер не может иметь длину за пределами Py_ssize_t.
        if p.size * p.degree // 2 > maxsize:
            return "UNKNOWN", None, "Список рёбер не помещается в адресном пространстве"
        packing = target == 2 and ((p.stage == 2 and p.w == 2 and p.l == 1) or (p.c == 2 and p.m == 1))
        graphs = _packing_candidates(p, deadline) if packing else _graphs(p, deadline)
        for edges in graphs:
            checked += 1
            if _reaches(p.size, edges, target, deadline):
                _poll(deadline)
                diameter = check_graph(p, edges)
                _poll(deadline)
                if diameter > target:
                    raise RuntimeError("Независимая проверка опровергла найденный диаметр")
                return "SAT", edges, f"Найден граф диаметра {diameter} за {checked} проверок"
        _poll(deadline)
    except (MemoryError, OverflowError):
        return "UNKNOWN", None, "Недостаточно памяти для перебора"
    except TimeoutError:
        return "UNKNOWN", None, f"Истёк срок перебора, рассмотрено графов {checked}"
    if packing:
        return "UNSAT", None, "Ни для одного основания нет паросочетания для диаметра два"
    return "UNSAT", None, f"Перебор завершён, проверено графов {checked}"
