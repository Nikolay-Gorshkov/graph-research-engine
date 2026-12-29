"""Точный вопрос D ≤ target при свободном выборе всех оснований.

Один литерал ребра используется во всех копиях своего уровня. Сначала
фиксируются цикл, квоты и связность. Ограничения на расстояния относятся
только к последнему графу. Условие для пары добавляется, когда найдено
нарушение. Каждое такое условие необходимо для любого решения и исключает
текущий граф. Поэтому без ограничений ресурсов достаточно конечного числа
итераций. Ответ SAT дополнительно проверяется обходом самого графа.
"""

from __future__ import annotations

from math import isfinite
from threading import TIMEOUT_MAX, Timer
from time import monotonic

from pysat.solvers import Solver

from .free_model import Spec

_TRUE = 1
_MAX_SIZE = 1024
_MAX_LITERALS = 5_000_000  # входные литералы, включая ограничения мощности
_BATCH = 32


class _Limit(Exception):
    """Результат при исчерпании ресурсов остаётся неизвестным."""


def _check(deadline):
    if monotonic() >= deadline:
        raise _Limit("Истёк срок решения SAT")


class _Model:
    """Инкрементальная модель для одного порога и одного экземпляра MiniCard."""

    def __init__(self, solver, p, deadline):
        self.solver = solver
        self.spec = p
        self.deadline = deadline
        self.top = _TRUE
        self.literals = 0
        self.paths = {}
        self.rounds = 0
        self._clause([_TRUE])
        n = p.n
        wheel = [[_TRUE] * n for _ in range(n)]
        self._fill(wheel, p.k - 2, n - 3, lambda i: range(i + 2, n if i else n - 1))
        cylinder = self._copies(wheel, p.w, p.l)
        if p.k == n - 1 and p.w > 1 and p.l < n * (p.w - 1) and len(cylinder) <= 128:
            self._order(cylinder, n)
        self.adj = self._copies(cylinder, p.c, p.m)
        self.last_edge = self.top

    def _reserve(self, count):
        self.literals += count
        if self.literals > _MAX_LITERALS:
            raise _Limit("Лимит объёма SAT-модели")

    def _clause(self, literals):
        self._reserve(len(literals))
        self.solver.add_clause(literals)

    def _fill(self, adj, quota, available, later):
        """Назначает переменные свободным парам одного уровня и точные квоты."""
        if quota == available:
            return  # Все пары этого уровня уже заполнены константой истины.
        rows = [[] for _ in adj]
        for i, row in enumerate(rows):
            _check(self.deadline)
            for j in later(i):
                self.top += 1
                adj[i][j] = adj[j][i] = self.top
                row.append(self.top)
                rows[j].append(self.top)
            # Учитываются и рёбра из предыдущих строк, и только что выданные.
            self._reserve(2 * len(row))
            self.solver.add_atmost(row, quota)
            self.solver.add_atmost([-x for x in row], len(row) - quota)

    def _copies(self, base, copies, quota):
        """Копирует номера литералов основания, добавляет связи разных копий."""
        if copies == 1:
            return base
        n = len(base)
        size = n * copies
        adj = []
        for i in range(size):
            _check(self.deadline)
            start = i // n * n
            row = [_TRUE] * size
            row[start : start + n] = base[i % n]
            adj.append(row)
        self._fill(adj, quota, size - n, lambda i: range((i // n + 1) * n, size))

        # Копии связного основания можно нумеровать в порядке обхода
        # остовного дерева графа копий. Каждая новая копия смежна с одной
        # из предыдущих. Порядок слоёв меняется сразу во всех цилиндрах,
        # а межцилиндровые рёбра перенумеровываются вместе с вершинами.
        # Так связен и сам цилиндр, даже если его диаметр ничем не ограничен.
        if quota < size - n:
            for start in range(n, size, n):
                _check(self.deadline)
                self._clause([adj[i][j] for i in range(start, start + n) for j in range(start)])
        return adj

    def _order(self, adj, n):
        """У полных колёс можно сортировать строки связей внутри каждого слоя.

        Перенумерация вершин слоя в каждой копии цилиндра одинаковая. В полном
        слое все рёбра цикла по-прежнему имеются. Выберем лексикографически
        наибольшую матрицу связей. Если у соседних строк слоя первый различный
        столбец z содержит 0 и 1, перестановка этих вершин увеличивает матрицу.
        При z до слоя первым изменится элемент столбца, при z после слоя —
        элемент строки. В обоих случаях 0 сменится на 1.
        """
        for i in range(len(adj) - 1):
            _check(self.deadline)
            if (i + 1) % n == 0:
                continue
            same = _TRUE
            for a, b in zip(adj[i], adj[i + 1]):
                if a == b:
                    continue
                self._clause([-same, a, -b])
                self.top += 1
                self._clause([-same, a, self.top])
                self._clause([-same, -b, self.top])
                same = self.top

    def _reach(self, i, j, radius, *, unique=False):
        """Литерал, истинность которого требует пути длины не более radius.

        Обычно достаточно прямых импликаций от требования к
        свидетелю пути. Все требования используются только положительно.
        Любой подходящий граф расширяется до модели присваиванием истинности
        реальной достижимости и выбором промежуточных вершин на путях.
        При unique и радиусе два учитываем все пути, включая невыбранные.
        """
        edge = self.adj[i][j]
        if radius == 1 or edge == _TRUE:
            return edge
        if i > j:
            i, j = j, i
        key = (i, j, radius)
        if key in self.paths:
            return self.paths[key]
        _check(self.deadline)
        left = radius // 2
        right = radius - left
        # Путь длины ≤ right уже подходит. Более длинный разрежем
        # после left шагов, оставив не более right до конца.
        short = self._reach(i, j, right)
        if short == _TRUE:
            return short
        options = [short]
        for z in range(len(self.adj)):
            if z == i or z == j:
                continue
            a = self._reach(i, z, left)
            b = self._reach(z, j, right)
            if a == b == _TRUE:
                self.paths[key] = _TRUE
                return _TRUE
            if a == _TRUE:
                options.append(b)
            elif b == _TRUE or a == b:
                options.append(a)
            else:
                self.top += 1
                self._clause([-self.top, a])
                self._clause([-self.top, b])
                if unique:
                    self._clause([-a, -b, self.top])
                options.append(self.top)
        if unique:
            self._reserve(len(options))
            self.solver.add_atmost(options, 1)
        self.top += 1
        self._clause([-self.top, *options])
        self.paths[key] = self.top
        return self.top

    def _tight_pairs(self):
        """При равенстве в подсчёте путей до других копий повторы невозможны.

        Пусть q — последняя квота, k — степень её основания. Из x вне
        своей копии доступны q соседей, до 2kq целей за внутренний шаг
        и переход, до q(q-1) за два перехода без возврата в x. Если
        сумма равна числу целей, все пути уникальны. Также у любой
        вершины не более одного соседа в каждой другой копии, иначе
        путь между двумя такими соседями вернулся бы в их копию.
        """
        p = self.spec
        size, q = (p.n * p.w, p.m) if p.c > 1 else (p.n, p.l)
        if not q or p.size - size != q * (2 * p.degree - q):
            return
        for i, row in enumerate(self.adj):
            for start in range(0, p.size, size):
                if start <= i < start + size:
                    continue
                self._reserve(size)
                self.solver.add_atmost(row[start : start + size], 1)
                if start > i:
                    for j in range(start, start + size):
                        self._clause([self._reach(i, j, 2, unique=True)])

    def _solve(self):
        _check(self.deadline)
        self.rounds += 1
        if not isfinite(self.deadline):
            return self.solver.solve()
        left = self.deadline - monotonic()
        if left <= 0:
            raise _Limit("Истёк срок решения SAT")
        timer = Timer(min(left, TIMEOUT_MAX), self.solver.interrupt)
        timer.daemon = True
        timer.start()
        try:
            result = self.solver.solve_limited(expect_interrupt=True)
        finally:
            timer.cancel()
            timer.join()
        _check(self.deadline)
        if result is None:
            raise _Limit("Поиск SAT прерван")
        return result

    def _graph(self):
        """Битовые маски соседей без петель, включая все копии и рёбра цикла."""
        values = bytearray(self.last_edge + 1)
        for literal in self.solver.get_model():
            if 0 < literal <= self.last_edge:
                values[literal] = 1
        rows = []
        for i, row in enumerate(self.adj):
            _check(self.deadline)
            mask = 0
            for j, literal in enumerate(row):
                if i != j and values[literal]:
                    mask |= 1 << j
            rows.append(mask)
        return rows

    def _violations(self, rows, target):
        """Обходит граф по уровням и выдаёт пары вне требуемого радиуса."""
        full = (1 << len(rows)) - 1
        for i, row in enumerate(rows):
            _check(self.deadline)
            frontier = row
            seen = row | (1 << i)
            for _ in range(1, target):
                if seen == full or not frontier:
                    break
                following = 0
                while frontier:
                    bit = frontier & -frontier
                    frontier ^= bit
                    following |= rows[bit.bit_length() - 1]
                frontier = following & ~seen
                seen |= frontier
            missing = (full ^ seen) & (-1 << (i + 1))
            while missing:
                bit = missing & -missing
                missing ^= bit
                yield i, bit.bit_length() - 1

    def search(self, target):
        if target == 2 and len(self.adj) <= 64:
            self._tight_pairs()
        while self._solve():
            rows = self._graph()
            cuts = 0
            for i, j in self._violations(rows, target):
                self._clause([self._reach(i, j, target)])
                cuts += 1
                if cuts >= _BATCH:
                    break
            if not cuts:
                edges = []
                for i, row in enumerate(rows):
                    _check(self.deadline)
                    row &= -1 << (i + 1)
                    while row:
                        bit = row & -row
                        row ^= bit
                        edges.append((i, bit.bit_length() - 1))
                return edges
        return None


def decide(
    p: Spec, target: int, deadline: float | None = None
) -> tuple[str, list[tuple[int, int]] | None, str]:
    """Решает D ≤ target для допустимого Spec. Срок задан по time.monotonic().

    SAT содержит все рёбра в общей нумерации. UNSAT выдаётся только после
    доказанного противоречия. Прерывание или нехватка памяти дают UNKNOWN.
    """
    if type(target) is not int or target < 1:
        raise ValueError("Порог диаметра должен быть положительным целым")
    end = float("inf") if deadline is None else deadline
    if end != end:
        raise ValueError("Некорректный срок SAT")
    try:
        _check(end)
        if target == 1 and p.degree < p.size - 1:
            return "UNSAT", None, "Диаметр один требует полного графа"
        if p.size > _MAX_SIZE:
            raise _Limit(f"SAT рассчитан на графы до {_MAX_SIZE} вершин")
        with Solver(name="mc") as solver:
            model = _Model(solver, p, end)
            edges = model.search(min(target, p.size - 1))
        _check(end)
        detail = f"MiniCard, итераций {model.rounds}, переменных {model.top}"
        return ("SAT" if edges is not None else "UNSAT"), edges, detail
    except _Limit as exc:
        return "UNKNOWN", None, str(exc)
    except MemoryError:
        return "UNKNOWN", None, "Недостаточно памяти для SAT"
