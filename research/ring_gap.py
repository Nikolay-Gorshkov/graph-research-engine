"""Минимальный диаметр стандартных кубических хордальных колец, см. docs/ring_gap.md."""

import argparse
import csv
import hashlib
from collections import defaultdict
from dataclasses import dataclass
from fractions import Fraction
from itertools import combinations, groupby, pairwise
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


def _strip_bound(n: int) -> int:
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


def _ceiling_root(n: int) -> int:
    """Наименьшее неотрицательное x, для которого x² ≥ n."""
    return isqrt(n - 1) + 1 if n > 0 else 0


def htg_lower_bound(n: int) -> int:
    """Учитывает расстояния от 6N до двух соседних квадратов, §5.1."""
    r = _radius(n)
    m = n // 2
    small = isqrt(12 * m)
    large = small + (small * small < 12 * m)
    left = small + _ceiling_root((12 * m - small * small + 2) // 3)
    best = m
    for e in (0, 1):
        right = 2 * large + _ceiling_root(large * large - 12 * m - 3 * e)
        wide = _ceiling_root(40 * m - 4 * e)
        d = min((left - e + 2) // 3, (right - 3 * e + 5) // 6, (wide - e + 4) // 5)
        best = min(best, d + (e - d) % 2)
    return max(2 * r + int(m > 3 * r * r), best)


def lower_bound(n: int) -> int:
    """Совмещает запреты для CR и оценку через соседние квадраты для всех HTG."""
    bound = max(_strip_bound(n), htg_lower_bound(n))
    pair = _square_family(n // 2)
    if pair is not None and gcd(*pair) > 1:
        j, w = pair
        bound = max(bound, 2 * j + w + 1 + _two_extra(j, w))
    return bound


def _square_family(m: int) -> tuple[int, int] | None:
    """Распознаёт m=j(3j+2w), j≥w², w≥2 по соседнему квадрату из §5.1."""
    g = _ceiling_root(12 * m)
    w = isqrt((g * g - 12 * m) // 4)
    j, rem = divmod(g - 2 * w, 6)
    if rem or w < 2 or j < w * w or j * (3 * j + 2 * w) != m:
        return None
    return j, w


def _two_extra(j: int, w: int) -> bool:
    """Распознаёт подсемейство с точной разностью два из §5.1."""
    return j == 2 * w * w and w % 4 == 1 and w >= 5


def _no_square(r: int, w: int, residual: int = 0) -> bool:
    """Исключает все требующие проверки ненулевые x=2r−k из §5.1."""
    # При x=−y верхний конец интервала равен
    # 4(y²−(w−r)y+r²+C). Выпуклость позволяет проверить только концы.
    negative = residual and max(1 - w + r, r * (2 * r - w)) + r * r + residual >= 0
    for x in range(-r if negative else 1, 2 * r + 1):
        if not x:
            continue
        z = x * (3 * x + 4 * w) + 4 * residual
        # Квадрат Y² должен попасть в [z, z+(2r−x)²]. Перебираем
        # корни Y этого короткого отрезка вместо всех сдвигов v.
        root = isqrt(z - 1) + 1 if z > 0 else 0
        limit = (2 * r - x) ** 2
        remainder = root * root - z
        while remainder <= limit:
            if isqrt(remainder) ** 2 == remainder:
                return False
            remainder += 2 * root + 1
            root += 1
    return True


def separation_certificate(r: int, j: int, w: int) -> bool:
    """Достаточные условия D_CR−D_Haar ≥ r при N=2j(3j+2w), без поиска диаметра."""
    if r < 1 or w < 12 * (r + 1) ** 2 or j < w * w or j % 2 or w % 2:
        return False
    for u in range(-r, r + 1):
        if gcd(j, w + u) == 1 or gcd(j - 2 * u, w + 3 * u) == 1:
            return False
    return _no_square(r, w)


def _primes_after(lower):
    """Последовательность малых простых для построения сертификатов."""
    n = lower + 1
    while True:
        if all(n % d for d in range(2, isqrt(n) + 1)):
            yield n
        n += 1


def _avoid_squares(r, w, modulus, primes):
    """Убирает по меньшей мере треть оставшихся пар за каждый новый модуль."""
    if _no_square(r, w):
        return w
    pending = [(4 * x, 3 * x * x + v * v) for x in range(1, 2 * r + 1) for v in range(2 * r - x + 1)]
    while pending:
        p = next(primes)
        squares = {i * i % p for i in range((p + 1) // 2)}
        # Среди p кандидатов найдётся тот, который даёт невычет
        # не менее чем для трети пар. Нуль считается квадратом.
        for residue in range(p):
            survivors = [(a, b) for a, b in pending if (a * residue + b) % p in squares]
            if 3 * len(survivors) <= 2 * len(pending):
                w += modulus * ((residue - w) * pow(modulus, -1, p) % p)
                modulus *= p
                pending = survivors
                break
        else:
            raise ArithmeticError("Не найден класс вычетов для исключения квадратов")
    return w


def _odd_gap(r):
    """Строит j,w и нечётное L для второй оси из §5.1."""
    target = r + 1
    c = target * target - target + 1
    j, root, modulus = 0, 1, 2
    used = set()
    for u in range(-r, r + 1, 2):
        for label, value in ((0, c - u), (2 * u, c - 3 * u)):
            for p in _primes_after(4 * target):
                if p in used:
                    continue
                match = next((v for v in range((p + 1) // 2) if (v * v - value) % p == 0), None)
                if match is not None:
                    used.add(p)
                    break
            inv = pow(modulus, -1, p)
            j += modulus * ((label - j) * inv % p)
            root += modulus * ((match - root) * inv % p)
            modulus *= p
    # На каждом [X,2X] не более 4|B|+1 плохих L для данной пары x,v.
    limit = r * (2 * r + 1) * (32 * r * c + 1) + 1
    start = limit * modulus
    root += start
    for _ in range(limit):
        w = root * root - c
        if _no_square(r, w):
            break
        root += modulus
    else:
        raise ArithmeticError("Исчерпан интервал выбора L")
    axis = 2 * root + 2 * target - 1
    # Дополнительное сравнение делает вторую ось примитивной.
    j += modulus * (-j * pow(modulus, -1, axis) % axis)
    j = w * w + (j - w * w) % (modulus * axis)
    return j, w


def separation_example(r: int) -> tuple[int, int]:
    """Прежняя серия с C=0 и точной разностью r. Для меньшего N см. exact_separation."""
    if type(r) is not int or r < 1:
        raise ValueError("Разрыв должен быть положительным целым")
    if r % 2:
        return _odd_gap(r)
    target = r + 1
    base = 1
    for p in _primes_after(1):
        if p > r:
            break
        if target % p:
            base *= p
    j = w = 0
    modulus = base
    primes = _primes_after(4 * target)
    for u in range(-r, r + 1):
        if gcd(base, u) > 1:
            continue
        for a, b in ((0, -u), (2 * u, -3 * u)):
            p = next(primes)
            inv = pow(modulus, -1, p)
            j += modulus * ((a - j) * inv % p)
            w += modulus * ((b - w) * inv % p)
            modulus *= p
    start = 12 * target * target
    w = _avoid_squares(r, start + (w - start) % modulus, modulus, primes)
    # У удалённых простых j уже ненулевой вычет. У остальных задаём 1.
    rest = w + target
    while (common := gcd(rest, modulus)) > 1:
        rest //= common
    if rest > 1:
        j += modulus * ((1 - j) * pow(modulus, -1, rest) % rest)
    size = modulus * rest
    j = w * w + (j - w * w) % size
    return j, w


def _odd_factors(n):
    """Различные нечётные простые делители t=O(r²)."""
    while n % 2 == 0:
        n //= 2
    p = 3
    while p * p <= n:
        if n % p == 0:
            yield p
            while n % p == 0:
                n //= p
        p += 2
    if n > 1:
        yield n


def _uniform_split(r):
    """Минимизирует σ(s)/s среди r=q+s с простым 0.7r<q<0.9r и нечётным делителем s."""
    prime = bytearray(b"\x01") * (r + 1)
    for p in range(2, isqrt(r) + 1):
        if prime[p]:
            prime[p * p :: p] = bytes((r - p * p) // p + 1)
    limit = (3 * r - 1) // 10
    sigma = [0] * (limit + 1)
    for factor in range(1, limit + 1):
        for i in range(factor, limit + 1, factor):
            sigma[i] += factor
    best = 0
    for s in range(r // 10 + 1, limit + 1):
        if s & (s - 1) and prime[r - s] and (not best or sigma[s] * best < sigma[best] * s):
            best = s
    return (r - best, best) if best else None


def _residual_gap(r, split=None):
    """Два соседних произведения с одной разностью квадратов C, §5.1.

    Вместо блокировки O(r) осей остаются одна или две центральные
    ориентации. На них запрещаем CR, сохраняя циклический фактор.
    """
    if split:
        large, small = split
        t, z = large + 2 * small, large - 2 * small
    elif r % 2:
        t, z = (r * r - 1) // 2, 0
    else:
        u = r // 2
        z = int(isqrt(2 * u * u - 1) ** 2 == 2 * u * u - 1)
        t = u * u + z * u - 1
    c = t * t - z * z
    target = r + z
    a1 = 2 * small if split else t + 1 + (r % 2 == 0) - target
    b1 = a1 + 2 * target
    offset = (3 * a1 + b1) // 2
    # Для нечётного r в центре вторую ось закрывает q|t,
    # для чётного — общий множитель два.
    if split:
        # У C=8sq вторая ось блокируется двумя простыми, по одному
        # для каждой ориентации пары (4s,2q).
        divisor = next(_odd_factors(small))
        factors = [divisor, large]
        q = divisor
        j, w, modulus = 1, 0, 2
        forbidden = divisor * large
    else:
        factors = list(_odd_factors(t))
        q = factors[0] if r % 2 else None
        j, w, modulus = (1, 0, 2) if r % 2 else ((t + z) % 2, 1 - z, 2)
        forbidden = t
    labels = sorted({t - z, t + z})
    for a in labels:
        forbidden *= (a - a1) * (a + a1)
    primes = (p for p in _primes_after(2) if forbidden % p)
    for a in labels:
        for sign in (-1, 1):
            p = next(primes)
            inv = pow(modulus, -1, p)
            j += modulus * ((sign * a - j) * inv % p)
            w += modulus * ((-sign * (t + a) - w) * inv % p)
            modulus *= p
    lower = max(12 * target**2, r**3) if split else 12 * target**3
    w = lower + (w - lower) % modulus
    while (q is not None and ((not split and w % q == 0) or (w + offset) % q == 0)) or not _no_square(
        target, w, c
    ):
        w += modulus
    for p in factors:
        label = 0 if split or p == q else 1 + int(a1 % p == 1)
        j += modulus * ((label - j) * pow(modulus, -1, p) % p)
        modulus *= p
    rest = w + offset
    while (common := gcd(rest, modulus)) > 1:
        rest //= common
    j += modulus * ((a1 + 1 - j) * pow(modulus, -1, rest) % rest)
    j = w * w + (j - w * w) % (modulus * rest)
    d = 2 * j + w
    m = j * (3 * j + 2 * w) + c
    center = 2 * j, j - t + z, j + t + z, d + z
    final = 2 * j, j - a1, j + b1, d + target
    for basis, bound in ((center, d + z), (final, d + target)):
        p0, q0, a0, b0 = basis
        if p0 * b0 - q0 * a0 != m or not _covers(bound, *basis):
            raise ArithmeticError("Неверное покрытие решётки")
    if gcd(*center) != 1 or gcd(j - a1, w + offset) != 1:
        raise ArithmeticError("Ошибка примитивности")
    for a in labels:
        if min(gcd(j - a, w + t + a), gcd(2 * j, j + 2 * t - a), gcd(j + a, w - t - a)) <= 1:
            raise ArithmeticError("Не исключена центральная ось")
    step = next(_steps(m, *final))
    shifts = _haar_shifts(m, *center)
    if haar_diameter(m, shifts) != d + z or diameter(2 * m, step) != d + target:
        raise ArithmeticError("Не совпадают диаметры явных графов")
    return dict(
        n=2 * m,
        j=j,
        w=w,
        residual=c,
        center=z,
        htg=d + z,
        haar=d + z,
        cr=d + target,
        gap=r,
        shifts=shifts,
        step=step,
    )


def exact_separation(r: int, *, legacy: bool = False, uniform: bool = False) -> dict:
    """Строит точный разрыв. legacy сохраняет серию C=0, uniform гарантирует N=O(r¹²)."""
    if type(r) is not int or r < 1:
        raise ValueError("Для точного построения нужен положительный целый разрыв")
    if legacy and uniform:
        raise ValueError("Серии legacy и uniform несовместимы")
    if r >= 4 and not legacy:
        return _residual_gap(r, _uniform_split(r) if uniform else None)
    j, w = separation_example(r)
    if not separation_certificate(r, j, w):
        raise ArithmeticError("Не выполнены условия сертификата разрыва")
    m = j * (3 * j + 2 * w)
    d = 2 * j + w
    shifts = _haar_shifts(m, 2 * j, j, j + 2, d + 1)
    if r % 2:
        root = isqrt(w + r * r + r + 1)
        basis = 2 * j - 1, j - root + r, j + root + r, d + r + 1
    else:
        basis = 2 * j, j, j + 2 * (r + 1), d + r + 1
    p, q, a, b = basis
    if p * b - q * a != m or not _covers(d + r + 1, *basis):
        raise ArithmeticError("Некорректный базис для верхней оценки")
    step = next(_steps(m, *basis))
    if haar_diameter(m, shifts) != d + 1 or diameter(2 * m, step) != d + r + 1:
        raise ArithmeticError("Диаметры явных конструкций не совпали с границами")
    return dict(n=2 * m, j=j, w=w, htg=d, haar=d + 1, cr=d + r + 1, gap=r, shifts=shifts, step=step)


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
        pair = _square_family(m)
        if pair is None:
            return None
        j, w = pair
        diameter = 2 * j + w
        if gcd(w, j) > 1:
            extra = 1 + _two_extra(j, w)
            step = next(_steps(m, 2 * j, j, j + 2 * extra, diameter + extra), None)
            return None if step is None else (diameter + extra, step)
        step = 2 * pow(w, -1, j) * (3 * j + 2 * w) - 3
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
    return _basis_diameter(*_ring_basis(n, step))


def _ring_basis(n: int, step: int) -> tuple[int, int, int, int]:
    """Проверяет параметры кольца и вычисляет приведённый базис."""
    if n < 6 or n % 2 or not (3 <= step <= n // 2 and step % 2):
        raise ValueError("Нужны чётное N ≥ 6 и нечётный шаг от 3 до N/2")
    return _shape(n // 2, step // 2)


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
    return _basis_diameter(*_haar_basis(m, shifts))


def _haar_basis(m: int, shifts: tuple[int, int, int]) -> tuple[int, int, int, int]:
    """Проверяет тройку сдвигов и вычисляет приведённый базис."""
    if m < 3 or len(shifts) != 3 or len({s % m for s in shifts}) != 3:
        raise ValueError("Нужны три различных по модулю m сдвига")
    s = (shifts[1] - shifts[0]) % m
    t = (shifts[2] - shifts[0]) % m
    g = gcd(m, s)
    if gcd(g, t) != 1:
        raise ValueError("Граф Хаара несвязен")
    horizontal = m // g
    offset = (t * pow(s // g, -1, horizontal)) % horizontal
    return _reduce_basis(horizontal, 0, offset, g)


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


def _part_size(d: int, p: int, q: int, a: int, b: int) -> int:
    """Число классов, покрытых плиткой T_d, по промежуткам между рядами, §6.5."""
    if d <= 0:
        return 0
    if d <= p:
        return (3 * d * d + 1) // 4
    size = p * b - q * a
    c = p - q
    upper_cut = min(c, (d + 1) // 2)
    lower_cut = max(q, p - d // 2)
    cuts = sorted((0, p, a, upper_cut, (a + lower_cut) % p))
    for left, right in pairwise(cuts):
        if left == right:
            continue
        row, x = divmod(left - a, p)
        low = row * q + (x if x < lower_cut else q)
        high = 0 if left < upper_cut else left - c
        gap = b - d + low - high
        slope = int(x < lower_cut) - int(left >= upper_cut)
        width = right - left
        if slope == 0:
            size -= max(0, gap) * width
        else:
            # Суммируем положительную часть последовательных целых чисел.
            if slope < 0:
                gap -= width - 1
            last = max(0, gap + width - 1)
            before = max(0, gap - 1)
            size -= (last * (last + 1) - before * (before + 1)) // 2
    return size


def _quadratic_cuts(e: int, p: int, q: int, a: int, b: int, limit: int) -> list[int]:
    """Делит диапазон 1 ≤ 2r+e < limit по сменам порядка границ столбцов, §6.5."""
    start = 1 - e
    stop = (limit - e + 1) // 2
    c = p - q
    cuts = {start, stop, (p - e) // 2 + 1}
    # Пары (s, x) представляют границы t = s*r + x.
    lines = [(0, x) for x in (0, p, a, c, a + q, a + q - p)]
    lines.extend(((1, e), (-1, a + p), (-1, a)))
    for i in (0, 1):
        # Нули зазора с ненулевым наклоном по t и смены знака постоянного зазора.
        lines.extend(((2, e - b + a - i * c), (-2, b - e + p - i * q)))
        cuts.add((b - e + (1 - i) * q) // 2 + 1)
        cuts.add((b - e - a + (i + 1) * c) // 2 + 1)
    for (s, x), (t, y) in combinations(lines, 2):
        if s != t:
            cuts.add((y - x) // (s - t) + 1)
    return sorted(r for r in cuts if start <= r <= stop)


@dataclass(frozen=True)
class DistanceProfile:
    """Профиль без списка вершин. Используйте ring_profile, htg_profile или haar_profile."""

    _basis: tuple[int, int, int, int]

    @property
    def order(self) -> int:
        """Число вершин в двух долях."""
        p, q, a, b = self._basis
        return 2 * (p * b - q * a)

    @property
    def diameter(self) -> int:
        """Максимальное расстояние."""
        return _basis_diameter(*self._basis)

    def sphere(self, radius: int) -> int:
        """Число вершин на расстоянии ровно radius, включая сам центр при радиусе 0."""
        return _part_size(radius + 1, *self._basis) - _part_size(radius - 1, *self._basis)

    def ball(self, radius: int) -> int:
        """Число вершин на расстоянии не больше radius."""
        return _part_size(radius + 1, *self._basis) + _part_size(radius, *self._basis)

    def distance_runs(self) -> tuple[tuple[int, int, int, int], ...]:
        """Сжатые слои (k, n, s, h) означают sphere(k + 2i) = s + hi при 0 ≤ i < n."""
        runs = []
        for e in (0, 1):
            cuts = _quadratic_cuts(e, *self._basis, self.diameter + 2)
            previous = 0
            for left, right in pairwise(cuts):
                start = 2 * left + e
                x = _part_size(start, *self._basis)
                # Первая разность на границе может пересекать две разные формулы.
                runs.append((start - 1, 1, x - previous, 0))
                previous = x
                count = right - left - 1
                if count:
                    first = _part_size(start + 2, *self._basis) - x
                    step = 0
                    if count > 1:
                        step = _part_size(start + 4, *self._basis) - x - 2 * first
                    runs.append((start + 1, count, first, step))
                    previous = x + first * count + step * count * (count - 1) // 2
        return tuple(runs)

    def transmission(self) -> int:
        """Точная сумма расстояний от любой вершины без цикла по всем радиусам."""
        total = 0
        for radius, count, first, step in self.distance_runs():
            indices = count * (count - 1) // 2
            squares = count * (count - 1) * (2 * count - 1) // 6
            total += radius * first * count + (radius * step + 2 * first) * indices + 2 * step * squares
        return total

    def wiener(self) -> int:
        """Сумма расстояний по неупорядоченным парам различных вершин."""
        return (self.order // 2) * self.transmission()

    def mean_distance(self) -> Fraction:
        """Среднее расстояние между разными вершинами как несократимая дробь."""
        return Fraction(self.transmission(), self.order - 1)


def ring_profile(n: int, step: int) -> DistanceProfile:
    """Подготавливает точные запросы расстояний для стандартного кольца."""
    return DistanceProfile(_ring_basis(n, step))


def htg_profile(columns: int, rows: int, jump: int) -> DistanceProfile:
    """Подготавливает точные запросы расстояний для сотового тора."""
    return DistanceProfile(_reduce_basis(*_htg_basis(columns, rows, jump)))


def polyhex_profile(p: int, q: int, t: int) -> DistanceProfile:
    """Профиль простого H(p,q,t) в нумерации Zhang, Xu, Yang (2006), включая p > 2q."""
    if p < 2 or q < 1 or not 0 <= t < p:
        raise ValueError("Для H(p,q,t) нужны p ≥ 2, q ≥ 1 и 0 ≤ t < p")
    return htg_profile(q, 2 * p, q + 2 * t)


def haar_profile(m: int, shifts: tuple[int, int, int]) -> DistanceProfile:
    """Подготавливает точные запросы расстояний для кубического графа Хаара."""
    return DistanceProfile(_haar_basis(m, shifts))


def minimum_with_mean(n: int) -> tuple[int, Fraction, list[int]]:
    """Среди оптимальных по диаметру CR находит все шаги с наименьшим средним."""
    d, steps = all_minima(n)
    sums = [(ring_profile(n, step).transmission(), step) for step in steps]
    best = min(sums)[0]
    return d, Fraction(best, n - 1), [step for total, step in sums if total == best]


def _tori(m: int, p: int, q: int, a: int, b: int, *, one_column: bool = False):
    """Восстанавливает все параметры HTG по трём осям и двум ориентациям."""
    # Ориентацию выбираем так, чтобы определитель в каждой системе был m.
    for x, y, u, v in ((p, q, a, b), (p - q, p, a - b, a), (-q, p - q, -b, a - b)):
        columns = gcd(y, v)
        if one_column and columns != 1:
            continue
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
    for _, rows, jump in _tori(m, p, q, a, b, one_column=True):
        if 3 <= jump <= rows // 2:
            yield jump


def _haar_shifts(m: int, p: int, q: int, a: int, b: int) -> tuple[int, int, int]:
    """Выбирает образующие на Z_m для решётки с НОД элементов базиса 1."""
    common = gcd(a, b)
    k = m // gcd(m, pow(common, m.bit_length(), m))
    s, t = (k * q - b) % m, (k * p - a) % m
    return 0, min(s, t), max(s, t)


def _square_deltas(p, product, top):
    """Перебирает оба знака по очереди, сохраняя порядок возрастания δ."""
    low = isqrt(product - 1) + 1
    for sign, roots in ((-1, range(top, low - 1, -1)), (1, range(low, top + 1))):
        for y in roots:
            remainder = y * y - product
            h = isqrt(remainder)
            if h * h != remainder or (not h and sign == 1):
                continue
            delta = y + sign * h
            if delta <= p and (delta - p) % 2 == 0:
                yield delta


def _product_bases(m: int, d: int, p: int, t: int, k: int, product: int):
    """Восстанавливает все базисы с заданным произведением (p−2q)(2a−p), §4."""
    if k < 0:
        return
    if not product and p % 2 == 0 and m % (p // 2) == 0:
        # При δ=0 интервал |s|≤2k и чётность a определяют все варианты.
        q = p // 2
        w = m // q
        start = max(0, q - k)
        for a in range(start + (w - start) % 2, min(q + k + 1, p), 2):
            b = (w + a) // 2
            if _covers(d, p, q, a, b):
                yield p, q, a, b

    u = k * k + product
    v = (t + k) ** 2 - product
    if min(u, v) < 0:
        return
    x = isqrt(u)
    if product > 0 and (x - 1) ** 2 < product:
        # Единственный возможный квадрат ((δ+s)/2)² равен x².
        if x * x < product or x > t + k:
            return
        h = isqrt(x * x - product)
        if h * h != x * x - product or (x - h - p) % 2:
            return
        deltas = range(x - h, min(p, x + h) + 1, max(1, 2 * h))
    elif product > 0 and (x - 1 - 4 * k // m.bit_length()) ** 2 < product:
        # На проверку корней уходит O(k+log N) операций.
        deltas = _square_deltas(p, product, min(x, t + k))
    else:
        y = isqrt(v)
        # (δ−k)² ≤ u ≤ (δ+k)² и (δ−t−k)² ≤ v.
        start = max(1, k - x, x + (x * x < u) - k, t + k - y)
        start += (p - start) % 2
        stop = min(p, k + x, t + k + y)
        deltas = range(start, stop + 1, 2)
    for delta in deltas:
        if product % delta:
            continue
        s = product // delta
        if (s + p) % 2:
            continue
        a = (s + p) // 2
        if 0 <= a < p:
            q = (p - delta) // 2
            b, rem = divmod(m + q * a, p)
            if not rem and _covers(d, p, q, a, b):
                yield p, q, a, b


def _period_ranges(m: int, d: int, bottom: int, top: int):
    """До перебора p оставляет не более двух интервалов для каждого g, §5.1."""
    e = d % 2
    c = 3 * d + e
    lower = (3 * c + _ceiling_root(48 * m - 3 * c * c) + 3) // 4
    upper = min(c, 4 * d + 2 * e - _ceiling_root(4 * (d * d + d * e - m)))
    if upper - lower > 3:
        return None  # Для широкого диапазона дешевле просеивать по p.
    ranges = []
    for g in range(lower, upper + 1):
        bound = 3 * (c - g) ** 2 + g * g - 12 * m
        if bound < 0:
            continue
        radius = isqrt(bound)
        first = max(bottom, g - 2 * d, (g - radius + 2) // 3)
        last = min(top, (g + radius) // 3)
        if first > last:
            continue
        hole = _ceiling_root(2 * d * g - 3 * d * d - 4 * m)
        if not hole:
            ranges.append((g, first, last))
        else:
            right = max(first, (g - d + hole + 1) // 2)
            left = min(last, (g - d - hole) // 2)
            if right <= last:
                ranges.append((g, right, last))
            if first <= left:
                ranges.append((g, first, left))
    return ranges


def _bases(m: int, d: int):
    """Перебирает покрывающие решётки, пока без выбора выделенного цикла."""
    r, half = d // 2, (d + 1) // 2
    top = min(d, isqrt(4 * m // 3))
    bottom = max(1, (m - half * half + r - 1) // r)
    if d * d + half * half < 2 * m:
        ranges = _period_ranges(m, d, bottom, top)
        if ranges is not None:
            for g, first, last in ranges:
                for p in range(last, first - 1, -1):
                    product = p * (3 * p - 2 * g) + 4 * m
                    yield from _product_bases(m, d, p, 2 * half - p, 2 * d + p - g, product)
            return
    for p in range(top, bottom - 1, -1):
        gap = p - half
        slack = p * r + half * half - m
        low = max(0, gap - slack // gap) if gap > 0 else 0
        if low > 0 and slack < low * gap:
            t = 2 * half - p
            left = -((slack // gap) ** 2)
            right = (t + slack // low) ** 2
            if right - left <= 6 * p:
                first = left + (4 * m - p * p - left) % (2 * p)
                for product in range(first, right + 1, 2 * p):
                    k = (4 * p * d - 4 * m - p * p + product) // (2 * p)
                    yield from _product_bases(m, d, p, t, k, product)
                continue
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
    start = htg_lower_bound(n)
    m = n // 2
    pair = _square_family(m)
    if pair is not None:
        j, w = pair
        if not cyclic or gcd(j, w) == 1:
            return 2 * j + w, iter(((2 * j, j, j, 2 * j + w),))
        start = 2 * j + w + 1 + _two_extra(j, w)

    def admissible(basis):
        return not cyclic or gcd(*basis) == 1

    d, _ = _optimum(m, start, admissible)
    return d, (z for z in _bases(m, d) if z[0] >= 2 and admissible(z))


def htg_isomorphism_key(columns: int, rows: int, jump: int) -> tuple[int, int, int]:
    """Минимальная тройка параметров изоморфного HTG за O(log N) операций, §6.6."""
    basis = _reduce_basis(*_htg_basis(columns, rows, jump))
    n = columns * rows
    if basis[:2] == (2, 0):
        # У обобщённой призмы различные решётки могут давать один и тот же граф.
        return 1, n, n // 2 - 1
    return min(_tori(n // 2, *basis))


def htg_minima(n: int, *, up_to_isomorphism: bool = False) -> tuple[int, list[tuple[int, int, int]]]:
    """Минимум и все параметры HTG на n вершинах либо по одному на класс изоморфизма."""
    d, bases = _optimal_bases(n, cyclic=False)
    if up_to_isomorphism:
        values = sorted(htg_isomorphism_key(*next(_tori(n // 2, *z))) for z in bases)
    else:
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
    d, c = minimum(n)
    pair = _square_family(n // 2)
    if pair is not None and gcd(*pair) == 1:
        return d, [c]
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
        strip = _strip_bound(n)
        if strip == 2 * r + 2 or (strip == 2 * r + 1 and n // 2 < 3 * r * r - r):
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
    mode.add_argument("--separation", type=int, metavar="R", help="построить заданный разрыв CR и Haar")
    parser.add_argument(
        "--uniform", action="store_true", help="использовать серию порядка O(R¹²) для --separation"
    )
    mode.add_argument("--verify", type=int, metavar="N", help="сверить все чётные порядки от 6 до N")
    mode.add_argument("--reference", type=Path, help="каталог Datasets версии f788ade")
    answer = parser.add_mutually_exclusive_group()
    answer.add_argument("--all", action="store_true", help="показать все оптимальные шаги")
    answer.add_argument("--step", type=int, help="вычислить диаметр для заданного шага")
    answer.add_argument(
        "--mean", action="store_true", help="среди оптимальных шагов минимизировать среднее расстояние"
    )
    args = parser.parse_args()
    if args.uniform and args.separation is None:
        parser.error("Для --uniform укажите --separation")
    if args.n is None and (args.all or args.step is not None or args.mean):
        parser.error("Для --all, --step или --mean укажите порядок кольца")
    if args.separation is not None:
        import json

        if args.separation < 1:
            parser.error("Нужен положительный целый разрыв")
        data = exact_separation(args.separation, uniform=args.uniform)
        try:
            result = json.dumps(data)
        except ValueError:
            # Не меняем глобальное ограничение Python на длину десятичной записи.
            result = json.dumps(
                {
                    key: [hex(x) for x in value] if key == "shifts" else hex(value)
                    for key, value in data.items()
                }
            )
        print(result)
    elif args.reference is not None:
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
        if args.mean:
            value, mean, steps = minimum_with_mean(args.n)
            print(f"N={args.n}  D_CR={value}  c={','.join(map(str, steps))}  среднее={mean}")
        elif args.step is not None:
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
