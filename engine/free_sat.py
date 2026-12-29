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


def _partition(p):
    """Число копий, размер основания и последняя квота. Колесо считаем одной копией."""
    if p.c > 1:
        return p.c, p.n * p.w, p.m
    return p.w, p.n, p.l


def _two_step_bounds(p):
    """Верхние оценки числа достижимых вершин внутри и вне своей копии.

    Пусть k — внутренняя степень, q — внешняя. Внутри доступны исходная
    вершина, до k² других по внутренним рёбрам и до q(q−1) за два перехода.
    Наружу имеется q прямых путей, 2kq смешанных и q(q−1) пар переходов.
    Из последнего числа вычитаем неизбежные возвраты. У каждой промежуточной
    вершины числа входов из других копий имеют сумму q. Сумма t(t−1) по этим
    числам минимальна при разнице не более единицы. Суммируя по всем вершинам
    и деля на порядок, получаем оценку в среднем по стартовой вершине.
    При равенстве с числом целей нет ни одного повторного попадания.
    """
    count, _, q = _partition(p)
    k = p.degree - q
    a, r = divmod(q, max(1, count - 1))
    returns = (count - 1) * a * (a - 1) + 2 * a * r
    return 1 + k * k + q * (q - 1), q * (2 * k + q) - returns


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

    def _lex(self, pairs):
        """Первая строка не меньше второй в лексикографическом порядке.

        Пока префиксы равны, same вынужденно истинно. При первом различии
        допустима только пара 1,0, после которой можно положить same ложным.
        """
        same = _TRUE
        for a, b in pairs:
            if a == b:
                continue
            self._clause([-same, a, -b])
            self.top += 1
            self._clause([-same, a, self.top])
            self._clause([-same, -b, self.top])
            same = self.top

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
            self._lex(zip(adj[i], adj[i + 1]))

    def _symmetry(self):
        """Выбирает представителей орбит только для свободной задачи.

        Один поворот или отражение во всех колёсах позволяет сделать слово
        хорд из нуля максимальным по всем началам и направлениям. Порядок
        копий при этом не меняется. При полном основании вместо этого можно
        переставлять все его вершины, как в _order.

        На каждом уровне сначала ставим копии, смежные с вершиной 0, по
        убыванию слов их связей с ней. Эти копии уже смежны с первой, а
        оставшиеся можно добавить по остовному дереву. Сортировка совместима
        с _order: у лексикографически наибольшей матрицы при связном порядке
        копий оба свойства выполняются, иначе можно увеличить первую строку
        или переставить соседние вершины. В блоке сначала упорядочиваем один
        общий цилиндр, затем сами цилиндры, не меняя внутренней нумерации.
        """
        p = self.spec
        n = p.n
        # Эвристика стоимости. При нескольких хордах в каждой строке
        # дополнительные сравнения могут замедлять поиск свидетеля.
        if p.k < n - 1 and p.k <= 4 and n <= 64:
            for i in range(n):
                _check(self.deadline)
                for sign in (1, -1):
                    if i or sign == -1:
                        self._lex(
                            (self.adj[0][j], self.adj[i][(i + sign * j) % n]) for j in range(2, n - 1)
                        )
        if p.c > 1 and p.k + p.l == n * p.w - 1 and p.size <= 128:
            self._order(self.adj, n * p.w)
        row = self.adj[0]
        for size, count, quota in ((n, p.w, p.l), (n * p.w, p.c, p.m)):
            if count <= 2 or quota == size * (count - 1):
                continue
            self._clause(row[size : 2 * size])
            if quota > 1:
                for start in range(size, (count - 1) * size, size):
                    _check(self.deadline)
                    self._lex(zip(row[start : start + size], row[start + size : start + 2 * size]))

    def _reach(self, i, j, radius, *, unique=False):
        """Литерал, истинность которого требует пути длины не более radius.

        Обычно достаточно прямых импликаций от требования к
        свидетелю пути. Все требования используются только положительно.
        Любой подходящий граф расширяется до модели присваиванием истинности
        реальной достижимости и выбором промежуточных вершин на путях.
        При unique и радиусе два учитываем все пути, включая невыбранные.
        """
        edge = self.adj[i][j]
        if radius == 1 or (edge == _TRUE and not unique):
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
        if short == _TRUE and not unique:
            return short
        options = [short]
        for z in range(len(self.adj)):
            if z == i or z == j:
                continue
            a = self._reach(i, z, left)
            b = self._reach(z, j, right)
            if a == b == _TRUE and not unique:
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
        """При равенствах в _two_step_bounds учитываем все пути, включая фиксированные."""
        p = self.spec
        count, size, q = _partition(p)
        inside, outside = _two_step_bounds(p)
        tight_out = count > 1 and p.size - size == outside
        if not tight_out and size != inside:
            return
        for i, row in enumerate(self.adj):
            _check(self.deadline)
            for start in range(0, p.size, size):
                own = start <= i < start + size
                if (own and size != inside) or (not own and not tight_out):
                    continue
                if not own and count > 2:
                    # При минимуме возвратов числа связей по копиям сбалансированы.
                    self._reserve(size)
                    self.solver.add_atmost(row[start : start + size], (q + count - 2) // (count - 1))
                for j in range(max(start, i + 1), start + size):
                    self._clause([self._reach(i, j, 2, unique=True)])

    def _solve(self):
        _check(self.deadline)
        self.rounds += 1
        if not isfinite(self.deadline):
            result = self.solver.solve()
            if result is None:
                raise _Limit("Поиск SAT прерван")
            return result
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
        if target == 2:
            count, size, quota = _partition(p)
            inside, outside = _two_step_bounds(p)
            if size > inside or p.size - size > outside:
                return "UNSAT", None, "Не хватает путей внутри или вне копии основания"
            # Если из x в копии A нет перехода в B, то в B достигаются
            # не более e(A,B) целей через A и quota*(quota−1) через третьи
            # копии. Если переход есть у всех x, то e(A,B) ≥ size и так.
            if (count - 1) * (size - quota * (quota - 1)) > size * quota:
                return "UNSAT", None, "Недостаточно рёбер между парами копий"
        if p.size > _MAX_SIZE:
            raise _Limit(f"SAT рассчитан на графы до {_MAX_SIZE} вершин")
        with Solver(name="mc") as solver:
            model = _Model(solver, p, end)
            model._symmetry()
            edges = model.search(min(target, p.size - 1))
        _check(end)
        detail = f"MiniCard, итераций {model.rounds}, переменных {model.top}"
        return ("SAT" if edges is not None else "UNSAT"), edges, detail
    except _Limit as exc:
        return "UNKNOWN", None, str(exc)
    except MemoryError:
        return "UNKNOWN", None, "Недостаточно памяти для SAT"
