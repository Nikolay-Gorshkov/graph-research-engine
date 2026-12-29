"""Минимальный диаметр стандартных кубических хордальных колец, см. docs/ring_gap.md."""

import argparse
import csv
import hashlib
from collections import defaultdict
from itertools import groupby
from math import gcd, isqrt
from pathlib import Path

if __package__:
    from . import chordal
else:
    import chordal


def _radius(n: int) -> int:
    """Находит первый r с n/2 <= 3r² + 3r + 1 в целых числах.

    @param n Чётное число вершин от шести.
    @return Радиус шара на чётной доле.
    """
    if n < 6 or n % 2:
        raise ValueError("Нужно чётное N не меньше 6")
    m = n // 2
    r = isqrt((m - 1) // 3)
    return r + int(m > 3 * r * (r + 1) + 1)


def lower_bound(n: int) -> int:
    """Учитывает полосы недостижимых порядков для обеих чётностей диаметра.

    @param n Чётное число вершин от шести.
    @return Нижняя граница только для обычных CR с нечётным шагом из чётных вершин.
    """
    r = _radius(n)
    m = n // 2
    even = 3 * r * r - r
    if n == 6 or m == even or m <= even - r + 1:
        return 2 * r
    maximum = 3 * r * (r + 1) + 1
    second = maximum - r
    if second < m < maximum or second - r + 1 < m < second - 1:
        return 2 * r + 2
    return 2 * r + 1


def construct(n: int) -> tuple[int, int] | None:
    """Выбирает одну оптимальную хорду без обхода и построения списка вершин.

    @param n Чётное число вершин от шести.
    @return Пара (диаметр, шаг) либо None вне доказанных серий.
    """
    r = _radius(n)
    m = n // 2
    maximum = 3 * r * (r + 1) + 1
    if n == 6:
        return 2, 3
    if m == 3 * r * r - r:
        diameter, step = 2 * r, 6 * r + 1
    elif m in (3 * r * r - 2 * r, 3 * r * r - 2 * r + 1):
        diameter, step = 2 * r, 6 * r - 1
    elif m in (maximum - r, maximum - r - 1):
        diameter, step = 2 * r + 1, 6 * r + 1
    elif m == maximum - 2 * r + 1:
        return 2 * r + 1, next(_steps(m, 2 * r, r - 1, r + 2, 2 * r + 1))
    elif m == maximum:
        diameter, step = 2 * r + 1, 6 * r + 3
    elif m == maximum - 1:
        diameter, step = 2 * r + 2, 6 * r + 3
    else:
        return None
    # При малых N шаг может быть длиннее N/2, отражение цикла меняет его знак.
    return diameter, min(step, n - step)


def _shape(m: int, h: int) -> tuple[int, int, int, int]:
    """Приводит ядро x + hy (mod m) к базису (p,q), (a,b), как в docs/ring_gap.md."""
    return _reduce_basis(m, 0, -h, 1)


def _short_basis(x: int, y: int, a: int, b: int) -> tuple[int, int, int, int]:
    """Ставит кратчайший вектор первым, сохраняя исходные оси."""
    while True:
        # Редукция Гаусса для квадратичной формы Q(x,y) = x² − xy + y².
        norm = x * x - x * y + y * y
        if norm > a * a - a * b + b * b:
            x, y, a, b = a, b, x, y
            continue
        inner = a * (2 * x - y) + b * (2 * y - x)
        if abs(inner) <= norm:
            break
        factor = (inner + norm) // (2 * norm)
        a, b = a - factor * x, b - factor * y
    # В гексагональной норме достаточно четырёх направлений.
    return min(
        ((x, y, a, b), (a, b, x, y), (x + a, y + b, x, y), (x - a, y - b, x, y)),
        key=lambda v: max(abs(v[0]), abs(v[1]), abs(v[0] - v[1])),
    )


def _reduce_basis(x: int, y: int, a: int, b: int) -> tuple[int, int, int, int]:
    """Нормализует произвольный базис решётки периодов полного ранга."""
    m = abs(x * b - y * a)
    x, y, a, b = _short_basis(x, y, a, b)
    if abs(y) > abs(x):
        x, y, a, b = y, x, b, a
    if x < 0:
        x, y = -x, -y
    if y < 0:
        x, y, a, b = x - y, -y, a - b, -b
    if 2 * y > x:
        y, b = x - y, a - b
    if x * b < y * a:
        a = -a
    a %= x
    return x, y, a, (m + y * a) // x


def _covers(d: int, p: int, q: int, a: int, b: int) -> bool:
    """Проверяет покрытие столбцов соседних рядов плиток с индексом pb − qa."""
    if p > d:
        return False
    half = (d + 1) // 2
    if p - q <= half:
        extra = min(q, max(0, p - q - a))
    elif a <= d - p:
        extra = p - half
    else:
        extra = p - q - min(a, half)
    return b + extra <= d


def diameter(n: int, step: int) -> int:
    """Вычисляет диаметр для одного шага за O(log n) арифметических операций."""
    if n < 6 or n % 2 or not (3 <= step <= n // 2 and step % 2):
        raise ValueError("Нужны чётное N ≥ 6 и нечётный шаг от 3 до N/2")
    return _basis_diameter(*_shape(n // 2, step // 2))


def _htg_basis(columns: int, rows: int, jump: int) -> tuple[int, int, int, int]:
    """Проверяет параметры и задаёт периоды бесконечной сетки по §2 Alspach (2020)."""
    if columns < 1 or rows < 4 or rows % 2 or (columns - jump) % 2:
        raise ValueError("Нужны m ≥ 1, чётное n ≥ 4 и ℓ той же чётности, что m")
    jump %= rows
    if columns == 1 and jump in (1, rows - 1):
        raise ValueError("При m=1 сдвиг ±1 повторяет ребро цикла")
    return rows // 2, 0, (columns - jump) // 2, columns


def htg_diameter(columns: int, rows: int, jump: int) -> int:
    """Вычисляет диаметр HTG(columns, rows, jump) в обозначениях Alspach (2020)."""
    return _basis_diameter(*_reduce_basis(*_htg_basis(columns, rows, jump)))


def _closest(dx: int, dy: int, x: int, y: int, a: int, b: int) -> tuple[int, int, int]:
    """Находит кратчайший представитель смещения по четырём кандидатам."""
    row = (x * dy - y * dx) // (x * b - y * a)
    axes = (x, y, x - y)
    axis = max(range(3), key=lambda i: abs(axes[i]))
    best = None
    for j in (row, row + 1):
        u, v = dx - j * a, dy - j * b
        col = (u, v, u - v)[axis] // axes[axis]
        for k in (col, col + 1):
            i, t = u - k * x, v - k * y
            candidate = max(abs(i), abs(t), abs(i - t)), i, t
            if best is None or candidate < best:
                best = candidate
    return best


def htg_route(
    columns: int, rows: int, jump: int, source: tuple[int, int], target: tuple[int, int]
) -> tuple[int, tuple[tuple[str, int], ...]]:
    """Возвращает расстояние и сжатый кратчайший путь в HTG, см. docs/ring_gap.md.

    Каждая пара (слово, число повторений) задаёт блок маршрута. Из вершины
    нечётной суммы индексов метки 0 и 1 идут по строкам +1 и −1, метка 2
    идёт в следующий столбец. Из вершин чётной суммы направления обратные.
    """
    basis = _short_basis(*_htg_basis(columns, rows, jump))
    for i, j in (source, target):
        if not (0 <= i < columns and 0 <= j < rows):
            raise ValueError("Координаты вершины вне диапазона")
    i, j = source
    k, t = target
    black = (i + j) % 2
    other = (k + t) % 2
    sign = 2 * black - 1
    dx = sign * ((k + t - i - j + other - black) // 2)
    dy = sign * (k - i)
    endings = (("", 0, 0),) if black == other else (("0", 0, 0), ("1", -1, 0), ("2", 0, 1))
    (length, x, y), last = min((_closest(dx - a, dy - b, *basis), label) for label, a, b in endings)
    blocks = []
    if x * y > 0:
        diagonal = min(abs(x), abs(y))
        blocks.append(("21" if x > 0 else "12", diagonal))
        delta = diagonal if x > 0 else -diagonal
        x, y = x - delta, y - delta
    if x:
        blocks.append(("01" if x > 0 else "10", abs(x)))
    if y:
        blocks.append(("20" if y > 0 else "02", abs(y)))
    if last:
        blocks.append((last, 1))
    return 2 * length + len(last), tuple(blocks)


def haar_diameter(m: int, shifts: tuple[int, int, int]) -> int:
    """Диаметр связного кубического графа Хаара на двух копиях Z_m.

    shifts — три разности индексов между долями. Для несвязного графа
    или совпадения сдвигов по модулю m поднимается ValueError.
    """
    if m < 3 or len(shifts) != 3 or len({s % m for s in shifts}) != 3:
        raise ValueError("Нужны три различных по модулю m сдвига")
    s = (shifts[1] - shifts[0]) % m
    t = (shifts[2] - shifts[0]) % m
    g = gcd(m, s)
    if gcd(g, t) != 1:
        raise ValueError("Граф Хаара несвязен")
    horizontal = m // g
    offset = (t * pow(s // g, -1, horizontal)) % horizontal
    return _basis_diameter(*_reduce_basis(horizontal, 0, offset, g))


def _basis_diameter(p: int, q: int, a: int, b: int) -> int:
    """Решает три линейных неравенства по диаметру для базиса с p ≤ √(4m/3)."""
    c = p - q
    # Минимальное целое d с d + ceil(d/2) ≥ x равно floor((2x+1)/3).
    # Решаем каждую из трёх ветвей _covers по отдельности.
    best = max(p, 2 * c - 1, b + min(q, max(0, c - a)))
    second = max(p + a, (2 * (b + p) + 1) // 3)
    if second < 2 * c - 1:
        best = min(best, second)
    third = max(p, b + c - a, (2 * (b + c) + 1) // 3)
    if third < min(2 * c - 1, p + a):
        best = min(best, third)
    return best


def _tori(m: int, p: int, q: int, a: int, b: int):
    """Восстанавливает все параметры HTG по трём осям и двум ориентациям."""
    # Ориентацию выбираем так, чтобы определитель в каждой системе был m.
    for x, y, u, v in ((p, q, a, b), (p - q, p, a - b, a), (-q, p - q, -b, a - b)):
        columns = gcd(y, v)
        rows = 2 * m // columns
        # ys + vt = columns, откуда offset = xs + ut.
        if v:
            s = pow(y // columns, -1, abs(v // columns))
            offset = (m * s + u * columns) // v
        else:
            offset = x
        jump = (columns - 2 * offset) % rows
        yield columns, rows, jump
        yield columns, rows, (-jump) % rows


def _steps(m: int, p: int, q: int, a: int, b: int):
    """Из параметров одностолбцовых HTG восстанавливает шаги CR."""
    for columns, rows, jump in _tori(m, p, q, a, b):
        if columns == 1 and 3 <= jump <= rows // 2:
            yield jump


def _haar_shifts(m: int, p: int, q: int, a: int, b: int) -> tuple[int, int, int]:
    """Выбирает образующие на Z_m для решётки с НОД элементов базиса 1."""
    common = gcd(a, b)
    k = m // gcd(m, pow(common, m.bit_length(), m))
    s, t = (k * q - b) % m, (k * p - a) % m
    return 0, min(s, t), max(s, t)


def _bases(m: int, d: int):
    """Перебирает покрывающие решётки, пока без выбора выделенного цикла."""
    r, half = d // 2, (d + 1) // 2
    top = min(d, isqrt(4 * m // 3))
    bottom = max(1, (m - half * half + r - 1) // r)
    for p in range(top, bottom - 1, -1):
        gap = p - half
        slack = p * r + half * half - m
        low = max(0, gap - slack // gap) if gap > 0 else 0
        for q in range(p // 2, low - 1, -1):
            # Ограничиваем сдвиг a, затем решаем 2m = p(2b − a) + (p − 2q)a.
            center = min(p - q, half)
            if q and slack < q * (p - center):
                left = max(0, center - slack // (p - q))
                right = min(p - 1, center + slack // q)
            else:
                left, right = 0, p - 1
            delta = p - 2 * q
            if not delta:
                if m % q:
                    continue
                w = m // q
                for a in range(left + (w - left) % 2, right + 1, 2):
                    b = (w + a) // 2
                    if _covers(d, p, q, a, b):
                        yield p, q, a, b
                continue
            # Перебираем только возможные значения delta * (a − left).
            residue = (2 * m - delta * left) % p
            for value in range(residue, delta * (right - left) + 1, p):
                offset, rem = divmod(value, delta)
                if rem:
                    continue
                a = left + offset
                b, rem = divmod(m + q * a, p)
                if not rem and _covers(d, p, q, a, b):
                    yield p, q, a, b


def _feasible(m: int, d: int):
    """Ищет все допустимые шаги при диаметре ≤ d. Возможны повторения."""
    for basis in _bases(m, d):
        yield from _steps(m, *basis)


def _optimum(m: int, start: int, admissible) -> tuple[int, tuple[int, int, int, int]]:
    """Удваивает отступ и минимизирует по первому успешному набору решёток."""
    lo, hi = start - 1, start
    while True:
        best, winner = hi + 1, None
        for basis in _bases(m, hi):
            d = _basis_diameter(*basis)
            if d >= best:
                continue
            if basis[0] < 2 or not admissible(basis):
                continue
            best, winner = d, basis
            if best == lo + 1:
                return best, winner
        if winner is not None:
            return best, winner
        if hi == m:
            raise AssertionError("Не найдено даже кольцо диаметра ≤ N/2")
        lo, hi = hi, min(m, start + 2 * (hi - start) + 1)


def _search(n: int) -> tuple[int, int]:
    """Выбирает решётку с выделенным циклом стандартного кольца."""
    m = n // 2
    d, basis = _optimum(m, lower_bound(n), lambda z: next(_steps(m, *z), None) is not None)
    return d, next(_steps(m, *basis))


def _optimal_bases(n: int, cyclic: bool):
    """Возвращает точный диаметр и поток базисов для HTG или циклической группы."""
    r = _radius(n)
    m = n // 2

    def admissible(basis):
        return not cyclic or gcd(*basis) == 1

    d, _ = _optimum(m, 2 * r + int(m > 3 * r * r), admissible)
    return d, (z for z in _bases(m, d) if z[0] >= 2 and admissible(z))


def htg_minima(n: int) -> tuple[int, list[tuple[int, int, int]]]:
    """Возвращает минимум и все параметры HTG(M, rows, jump) при M*rows = n."""
    d, bases = _optimal_bases(n, cyclic=False)
    values = sorted(params for z in bases for params in _tori(n // 2, *z))
    return d, [params for params, _ in groupby(values)]


def haar_minima(n: int) -> tuple[int, list[tuple[int, int, int]]]:
    """Возвращает минимум на n вершинах и представителей троек по S ↦ uS + v.

    Множитель u обратим по модулю n/2. Граф состоит из двух долей по n/2 вершин.
    """
    d, bases = _optimal_bases(n, cyclic=True)
    records = sorted((min(_tori(n // 2, *z)), _haar_shifts(n // 2, *z)) for z in bases)
    return d, [next(group)[1] for _, group in groupby(records, key=lambda pair: pair[0])]


def _cycle_order(columns: int, rows: int, jump: int):
    """Пробует построить нумерацию по циклу без перебора перестановок."""
    if columns == 1:
        return list(range(rows))
    order = []
    if columns % 2 == 0:
        height = gcd(rows, jump)
        for turn in range(rows // height):
            start = (turn * jump) % rows
            for i in range(columns):
                block = range(i * rows + start, i * rows + start + height)
                order.extend(reversed(block) if i % 2 else block)
        return order
    # В каждом столбце выбираем одно из двух вертикальных паросочетаний.
    shift = (jump + columns) // 2
    for down in range(columns + 1):
        if gcd(shift - down, rows // 2) == 1:
            break
    else:
        return None
    j = 0
    for _ in range(rows // 2):
        for i in range(columns):
            order.append(i * rows + j)
            j = (j + (-1 if i < down else 1)) % rows
            order.append(i * rows + j)
        j = (j + jump) % rows
    return order


def _matching(columns: int, rows: int, jump: int, order: list[int]) -> tuple[tuple[int, int], ...]:
    """Проверяет цикл и возвращает третьи рёбра в новой нумерации."""
    size = columns * rows
    pos = [-1] * size
    for k, u in enumerate(order):
        if not 0 <= u < size or pos[u] != -1:
            raise AssertionError("Повтор или неверный номер в цикле")
        pos[u] = k
    if len(order) != size:
        raise AssertionError("Неполный цикл")
    chords = []
    for k, u in enumerate(order):
        i, j = divmod(u, rows)
        wrap, col = divmod(i + (1 if (i + j) % 2 else -1), columns)
        neighbors = {
            pos[i * rows + (j + 1) % rows],
            pos[i * rows + (j - 1) % rows],
            pos[col * rows + (j + wrap * jump) % rows],
        }
        remaining = neighbors - {(k - 1) % size, (k + 1) % size}
        if len(remaining) != 1:
            raise AssertionError("Нумерация не задаёт гамильтонов цикл")
        v = remaining.pop()
        if k < v:
            chords.append((k, v))
    if len(chords) != size // 2:
        raise AssertionError("Неверное число хорд")
    return tuple(chords)


def optimal_wheel(
    n: int, *, cyclic: bool = False
) -> tuple[int, tuple[int, int, int], tuple[tuple[int, int], ...]] | None:
    """Выбирает оптимальный HTG или циклический граф Хаара и выдаёт хорды для GRE.

    Возвращает диаметр внутри семейства, параметры HTG и хорды в порядке
    обхода. None означает только неудачу двух простых способов выбора цикла.
    """
    d, bases = _optimal_bases(n, cyclic)
    for basis in bases:
        for params in _tori(n // 2, *basis):
            order = _cycle_order(*params)
            if order is not None:
                return d, params, _matching(*params, order)
    return None


def all_minima(n: int) -> tuple[int, list[int]]:
    """Возвращает точный минимум и все достигающие его шаги, как chordal.minimum."""
    d, _ = minimum(n)
    return d, [step for step, _ in groupby(sorted(_feasible(n // 2, d)))]


def minimum(n: int) -> tuple[int, int]:
    """Дополняет явные конструкции точным поиском по параметрам решётки.

    @param n Чётное число вершин от шести.
    @return Минимальный диаметр и один достигающий его шаг.
    """
    solution = construct(n)
    if solution is not None:
        return solution
    return _search(n)


def verify(limit: int) -> tuple[int, int, int]:
    """Сверяет оценки с перебором всех шагов, а конструкции также с обходом графа.

    @param limit Наибольший проверяемый порядок включительно.
    @return Число порядков, число попаданий в запрещённые интервалы и число конструкций.
    """
    if limit < 6:
        raise ValueError("Верхняя граница проверки должна быть не меньше 6")
    total = excluded = built = 0
    for n in range(6, limit + 1, 2):
        diameter, steps = chordal.minimum(n)
        bound = lower_bound(n)
        if all_minima(n) != (diameter, steps):
            raise AssertionError((n, diameter, steps))
        if bound > diameter:
            raise AssertionError((n, bound, diameter))
        total += 1
        r = _radius(n)
        if bound == 2 * r + 2 or (bound == 2 * r + 1 and n // 2 < 3 * r * r - r):
            excluded += 1
        result = construct(n)
        if result is None:
            continue
        d, step = result
        if d != diameter or step not in steps or max(chordal.distances(n, step, 0)) != d:
            raise AssertionError((n, result, diameter, steps))
        built += 1
    return total, excluded, built


def check_reference(directory: Path) -> tuple[int, int, int]:
    """Сверяет все минимумы и полные списки шагов пяти CSV публикации f788ade."""
    files = {
        "12-4000": "158d8b9662d5d001af132110cd7bf0b59e592d416b7c55732f6b1d25be2868f9",
        "4000-24118": "44154c0d34d02f35e49281c7be6a6519ff5851556e1862f37b67702d03bcfa52",
        "24000-40118": "32044edccd9b2b116b092e5e243afff201528840d3c490c278d5ab0acaa212d0",
        "40100-50118": "d5e107d04e42ccdfaa0bc3d4301323bcf29a85d70190511ae8ca3d860721d051",
        "50100-60118": "16aa2b204054e32f984dbe41b0a5c6da9d53fc573c3ce9bf575992862c30cc9d",
    }
    published = defaultdict(set)
    rows = 0
    for interval, expected in files.items():
        path = directory / f"chord-opt-{interval}.csv"
        if hashlib.sha256(path.read_bytes()).hexdigest() != expected:
            raise ValueError(f"Контрольная сумма {path.name} не совпадает с версией f788ade")
        with path.open(encoding="utf-8-sig", newline="") as stream:
            for row in csv.reader(stream):
                if not any(cell.strip() for cell in row):
                    continue
                n, step, d = map(int, row)
                rows += 1
                published[n].add((d, step))
    if sorted(published) != list(range(12, 60119, 2)):
        raise ValueError("Неполный ряд порядков")
    for n, pairs in published.items():
        d, steps = all_minima(n)
        if {(d, step) for step in steps} != pairs or any(diameter(n, s) != d for s in steps):
            raise AssertionError((n, d, steps, pairs))
    return len(published), sum(map(len, published.values())), rows


def main():
    """Вычисляет одну оптимальную пару или проверяет диапазон порядков."""
    parser = argparse.ArgumentParser(description=__doc__)
    mode = parser.add_mutually_exclusive_group(required=True)
    mode.add_argument("n", nargs="?", type=int, help="чётный порядок кольца")
    mode.add_argument("--verify", type=int, metavar="N", help="сверить все чётные порядки от 6 до N")
    mode.add_argument("--reference", type=Path, help="каталог Datasets версии f788ade")
    answer = parser.add_mutually_exclusive_group()
    answer.add_argument("--all", action="store_true", help="показать все оптимальные шаги")
    answer.add_argument("--step", type=int, help="вычислить диаметр для заданного шага")
    args = parser.parse_args()
    if args.n is None and (args.all or args.step is not None):
        parser.error("Для --all или --step укажите порядок кольца")
    if args.reference is not None:
        total, pairs, rows = check_reference(args.reference)
        print(f"Проверено порядков {total}, различных решений {pairs}, строк {rows}")
    elif args.verify is not None:
        if args.verify < 6:
            parser.error("Верхняя граница проверки должна быть не меньше 6")
        total, excluded, built = verify(args.verify)
        print(f"Проверено порядков {total}, из них в полосах исключений {excluded}, конструкций {built}")
    else:
        if args.n < 6 or args.n % 2:
            parser.error("Нужно чётное N не меньше 6")
        if args.step is not None:
            try:
                value = diameter(args.n, args.step)
            except ValueError as exc:
                parser.error(str(exc))
            print(f"N={args.n}  c={args.step}  D={value}")
        else:
            if args.all:
                value, steps = all_minima(args.n)
                chords = ",".join(map(str, steps))
            else:
                value, step = minimum(args.n)
                chords = str(step)
            print(f"N={args.n}  D_CR={value}  c={chords}  нижняя граница={lower_bound(args.n)}")


if __name__ == "__main__":
    main()
