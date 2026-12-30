"""Дополнительные прямые оценки. Для каждого правила строится один граф.

При выдаче рёбер используется то же правило с теми же параметрами.
Код конструкции в нативном модуле соответствует cpp/free_construct.hpp.
Неудача любого построения ничего не говорит о нижней границе.
"""

from dataclasses import dataclass
from functools import partial
from math import gcd

from . import free_dense, free_double, free_layers, free_orbits, free_sparse
from .free_block import recursive_edges
from .free_model import Bound, Builder, Spec
from .free_witness import check_graph

try:
    from . import _native
except ImportError:
    free_construction = None
    _native_kinds = 0
else:
    # Старые сборки умеют строить только варианты 0–2.
    free_construction = _native.free_construction if hasattr(_native, "free_odd_wheel") else None
    _native_kinds = getattr(_native, "free_construction_kinds", 8)


@dataclass(frozen=True, slots=True)
class Construction:
    reason: str
    builder: Builder
    kind: int

    def diameter(self, p):
        if free_construction is not None and self.kind < _native_kinds:
            return free_construction(p.n, p.k, p.w, p.l, p.c, p.m, self.kind)
        graph = self.builder(p)
        return check_graph(p, graph) if graph is not None else 0


SPARSE = Construction("Аффинное распределение концов по направлениям между колёсами", free_sparse.edges, 4)
DENSE = Construction("Жадное покрытие разностей и сумм между колёсами", free_dense.edges, 3)
CYCLIC = Construction("Жадное покрытие сдвигами между двумя цилиндрами", free_double.edges, 5)
ORBIT = Construction("Жадное покрытие на двух орбитах", free_orbits.edges, 6)
HALVES = Construction("Жадное покрытие сдвигами между половинами цилиндра", free_double.halves, 7)


def _ports(p: Spec, *, base: Builder, stride: int):
    """Распределение концов по кругу цилиндров при 1≤M<C−1 (гл. 4).

    Каждый конец получает направление. У одной вершины M последовательных
    направлений различны. Списки для d и −d имеют равные длины, что даёт
    паросочетание на каждом стыке. Направление 1 всегда представлено.
    """
    if not 1 <= p.m < p.c - 1:
        return None
    inner = base(Spec(p.n, p.k, p.w, p.l))
    if inner is None:
        return None
    size = p.n * p.w
    while gcd(stride, size) != 1:
        stride += 1
    result = [(i * size + x, i * size + y) for i in range(p.c) for x, y in inner]
    ports = free_layers._ports(size, p.c, p.m)
    for d in range(1, p.c // 2 + 1):
        for i in range(p.c // 2 if 2 * d == p.c else p.c):
            j = (i + d) % p.c
            for x, y in zip(ports[d], ports[-d], strict=True):
                u, v = i * size + x * stride % size, j * size + y * stride % size
                result.append((min(u, v), max(u, v)))
    return result


PORTS = (
    Construction(
        "Круг цилиндров с аффинными связями слоёв", partial(_ports, base=recursive_edges, stride=2), 8
    ),
    Construction("Круг цилиндров со сдвигами концов", partial(_ports, base=free_sparse.edges, stride=1), 9),
    Construction(
        "Круг цилиндров с табличной нумерацией", partial(_ports, base=free_layers.layer_edges, stride=1), 10
    ),
)


def rules(p):
    if p.c == 1:
        yield SPARSE
        if p.l >= p.w - 1 and 2 * p.k < p.n - 1:
            yield DENSE
    elif p.c == 2 and free_double.use_cyclic(p):
        yield CYCLIC
    if not p.n % 2:
        yield ORBIT
    if p.c == 1 and p.w % 2 == 0 and p.size >= 16:
        yield HALVES
    if 1 <= p.m < p.c - 1:
        yield from PORTS


def append_bounds(p: Spec, limits, lower):
    if p.w == 1 or p.size > 128:
        return
    for rule in rules(p):
        if d := rule.diameter(p):
            limits.append(Bound(None, d, rule.reason, rule.builder))
            if d <= lower:
                break
