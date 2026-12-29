"""Дополнительные прямые оценки. Для каждого правила строится один граф.

При выдаче рёбер используется то же правило с теми же параметрами.
Код конструкции в нативном модуле соответствует cpp/free_construct.hpp.
Неудача любого построения ничего не говорит о нижней границе.
"""

from dataclasses import dataclass

from . import free_dense, free_double, free_orbits, free_sparse
from .free_model import Bound, Builder, Spec
from .free_witness import check_graph

try:
    from . import _native
except ImportError:
    free_construction = None
else:
    # Старые сборки умеют строить только варианты 0–2.
    free_construction = _native.free_construction if hasattr(_native, "free_odd_wheel") else None


@dataclass(frozen=True, slots=True)
class Construction:
    reason: str
    builder: Builder
    kind: int

    def diameter(self, p):
        if free_construction is not None:
            return free_construction(p.n, p.k, p.w, p.l, p.c, p.m, self.kind)
        graph = self.builder(p)
        return check_graph(p, graph) if graph is not None else 0


SPARSE = Construction("Аффинное распределение концов по направлениям между колёсами", free_sparse.edges, 4)
DENSE = Construction("Жадное покрытие разностей и сумм между колёсами", free_dense.edges, 3)
CYCLIC = Construction("Жадное покрытие сдвигами между двумя цилиндрами", free_double.edges, 5)
ORBIT = Construction("Жадное покрытие на двух орбитах", free_orbits.edges, 6)
HALVES = Construction("Жадное покрытие сдвигами между половинами цилиндра", free_double.halves, 7)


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


def append_bounds(p: Spec, limits, lower):
    if p.w == 1 or p.size > 128:
        return
    for rule in rules(p):
        if d := rule.diameter(p):
            limits.append(Bound(None, d, rule.reason, rule.builder))
            if d <= lower:
                break
