"""Две системы строк и разностные свидетельства для колёс диаметра два.

Все размеры, на которых применяем основание, следуют из размеров его
множеств. Поиск при запросе не производится. Увеличение степени сохраняет
обязательный цикл и пути длины два. См. _complete в free_wheel.
"""

# Два ряда Z_m. Первые два кортежа задают пары шагов внутри рядов,
# третий — сдвиги между рядами. При нечётной внутренней степени
# добавлен также антипод. Малые разностные сертификаты найдены отжигом.
_CYCLIC = {
    111: ((30, 37), (7, 44), (0, 1, 21, 22, 32, 33, 48, 50, 64, 86, 90, 91, 103, 109), 0),
    15: ((3,), (6,), (0, 1, 9, 11), 0),
    20: ((4,), (8,), (0, 1, 5, 7, 10), 0),
    35: ((7,), (14,), (0, 1, 10, 16, 20, 25, 33), 0),
    40: ((16,), (8,), (0, 1, 2, 5, 11, 12, 15, 22), 0),
    48: ((8,), (16,), (0, 1, 5, 11, 12, 14, 26, 31), 1),
    63: ((14, 21), (7, 28), (0, 1, 16, 28, 40, 53, 59, 61, 62), 0),
    99: ((11, 44), (22, 33), (0, 1, 15, 19, 21, 24, 26, 36, 53, 61, 71, 84), 0),
    108: ((12, 48), (24, 36), (0, 1, 41, 43, 62, 63, 66, 80, 93, 95, 98, 100, 106), 0),
    110: ((11, 44), (22, 33), (0, 1, 26, 29, 31, 38, 41, 59, 65, 79, 94, 98, 102), 1),
    120: ((12, 36), (24, 48), (0, 1, 22, 28, 32, 41, 55, 57, 62, 72, 75, 83, 114), 1),
}


def _cyclic(m):
    """Для двух шагов в ряду достаточно P+P ∪ (J−J) = Z_m для
    обоих множеств шагов P с добавленным нулём. Между рядами
    достаточно J+(P₀∪P₁)=Z_m. Проверяем эти равенства в тестах.
    Сдвиги 0 и 1 дают цикл Y₀,X₀,Y₁,X₁,...
    """
    left, right, shifts, opposite = _CYCLIC[m]
    rows = [set() for _ in range(2 * m)]
    for i in range(m):
        for side, steps in enumerate((left, right)):
            x = 2 * i + 1 - side
            for z in steps:
                rows[x].update(((x + 2 * z) % (2 * m), (x - 2 * z) % (2 * m)))
            if opposite:
                rows[x].add((x + m) % (2 * m))
        for z in shifts:
            x, y = 2 * i + 1, 2 * ((i + z) % m)
            rows[x].add(y)
            rows[y].add(x)
    return rows


# Размер поля, шаги в строках X и Y, порядок обхода одной строки
# каждого типа и порядок строк второго типа. При q=4 первая строка
# X использует иной путь для замыкания цикла. При простом q строки
# обходим с постоянными шагами, порядок строк естественный.
_FIELDS = {
    4: ((1, 2), (1, 3), (0, 1, 3, 2), (0, 1, 2, 3), (0, 1, 2, 3)),
    5: ((2, 3), (1, 4), (0, 2, 4, 1, 3), range(5), range(5)),
    7: ((2, 3, 4, 5), (1, 2, 5, 6), (0, 2, 4, 6, 1, 3, 5), range(7), range(7)),
    8: (
        (1, 2, 3, 4),
        (1, 5, 6, 7),
        (0, 1, 2, 3, 7, 4, 5, 6),
        (0, 1, 4, 2, 5, 3, 6, 7),
        (0, 1, 2, 3, 4, 5, 7, 6),
    ),
    9: ((4, 5, 7, 8), (1, 2, 3, 6), (0, 4, 2, 3, 7, 5, 6, 1, 8), (0, 1, 2, 5, 3, 4, 7, 6, 8), range(9)),
    11: ((2, 3, 5, 6, 8, 9), (1, 4, 7, 10), (0, 2, 4, 6, 8, 10, 1, 3, 5, 7, 9), range(11), range(11)),
}


def _field(q):
    if q == 9:
        # x=3a+b представляет ai+b над F₃, i²=−1.
        def add(x, y):
            return 3 * ((x // 3 + y // 3) % 3) + (x + y) % 3

        def mul(x, y):
            a, b = divmod(x, 3)
            c, d = divmod(y, 3)
            return 3 * ((a * d + b * c) % 3) + (b * d - a * c) % 3
    elif q % 2 == 0:
        # X²=X+1 либо X³=X+1.
        def add(x, y):
            return x ^ y

        def mul(x, y):
            z = 0
            while x:
                if x & 1:
                    z ^= y
                x //= 2
                y *= 2
                if y >= q:
                    y ^= q + 3
            return z
    else:

        def add(x, y):
            return (x + y) % q

        def mul(x, y):
            return x * y % q

    return add, mul


def _plan(n, k):
    """Число копий в строках Y. Первая подходящая формула однозначна."""
    if n < 32 or n > 264:
        return None
    from math import isqrt

    q = isqrt(n // 2)
    if q not in _FIELDS:
        return None
    s = n - 2 * q * q
    t = k - q - len(_FIELDS[q][0])
    if t < 0:
        return None
    if not s:
        return q, ()
    if q == 11:
        a, b = divmod(s, 11)
        copies = (11,) * a + ((9, 1) if b == 10 else (b,) if b else ())
    elif q == 9:
        a, b = divmod(s, 9)
        c, d = divmod(b, 3)
        copies = (9,) * a + ((3 * c,) if c else ()) + ((d,) if d else ())
        if t < 3 and s > t:
            return None
    else:
        return None
    if len(copies) <= min(q, t):
        return q, copies
    return None


def _rows(q, copies):
    """Схема McKay–Miller–Širáň с дополнением выбранных строк.

    Исходное семейство: A Note on Large Graphs of Diameter Two and
    Given Maximum Degree (1998), J. Combin. Theory B, 74, 110–118.
    https://www.sciencedirect.com/science/article/pii/S0095895698918287

    По одному ребру X(i,y)–Y(j,y+ij) при каждой паре индексов.
    Разные строки одной стороны имеют общего соседа по линейному
    уравнению в поле. Множества шагов каждой строки с нулём имеют
    сумму со значениями из того же множества, покрывающую поле.
    Вместе множества обоих типов содержат все ненулевые шаги.
    Поэтому между сторонами также хватает двух шагов.

    Копия Y получает те же связи с X. По каждому шагу строки ей
    достаточно одной из двух версий нужного соседа. Используем копию,
    если она есть, иначе оригинал. Добавочные рёбра к оригиналам
    с разностями 0, ±1 обеспечивают диаметр два внутри расширенной
    строки. Малые варианты проверяются исчерпывающе в тестах.
    """
    add, mul = _field(q)
    S, T, A, B, J = _FIELDS[q]
    minus_one = 1 if q % 2 == 0 else 2 if q == 9 else q - 1
    negative = tuple(mul(minus_one, x) for x in range(q))
    order = []
    count = {}
    y = 0
    for i, j in enumerate(J):
        path = (0, 2, 3, 1) if q == 4 and not i else A
        order.extend((0, i, add(y, u)) for u in path)
        z = add(order[-1][2], mul(i, j))
        size = copies[i] if i < len(copies) else 0
        count[j] = {add(z, u) for u in B[:size]}
        for h, u in enumerate(B):
            x = add(z, u)
            if h >= size:
                order.append((1, j, x))
            elif q == 9 and h % 2:
                order.extend(((2, j, x), (1, j, x)))
            else:
                order.extend(((1, j, x), (2, j, x)))
        y = add(order[-1][2], negative[mul((i + 1) % q, j)])
    pos = {v: x for x, v in enumerate(order)}
    rows = [set() for _ in order]

    def join(x, v):
        b = pos[v]
        rows[x].add(b)
        rows[b].add(x)

    for x, (side, i, b) in enumerate(order):
        if side == 0:
            for a in S:
                join(x, (0, i, add(a, b)))
        else:
            for j in range(q):
                join(x, (0, j, add(b, negative[mul(i, j)])))
            for a in T:
                z = add(a, b)
                join(x, (2 if side == 2 and z in count[i] else 1, i, z))
            if side == 2:
                for a in (0, 1, negative[1]):
                    join(x, (1, i, add(a, b)))
    return rows


# Независимо проверяемая последовательность копий в плоскости порядка 13.
# Каждая прямая несёт не более трёх точек, абсолютная — не более четырёх.
_ARC = (0, 1, 88, 140, 168, 22, 25, 81, 132, 141, 86, 136, 30, 21, 58, 44, 98, 62, 99, 8, 177, 91, 12, 19)
# Короткий базис cpp/double_start.hpp, modular().
_MARKS = (0, 1, 18, 34, 46, 60, 72, 92, 95, 97, 101, 108, 116, 138)


def _projection(n, k):
    """Два вида расширения графа Зингера, см. free_wheel._singer_order.

    Цепочка из s копий использует имена первых s точек дуги. Переносим
    первый ноль в конец, получая копии 1 и 0 по концам. Вершина x
    получает по соседу для каждой копии на прямой
    2A−x. При q=13 хватает K=17 по ограничению нагрузки. На старых
    вершинах степень не ниже 13, на новых 15 либо 16. Остаток не менее
    183·3+14−13s+2>2·18·4, поэтому применим _complete.

    При чётном q множество 2A есть сдвиг A. Одна новая вершина
    соединяется с A, то есть ровно с корнями удалённых петель, включая
    концы гамильтонова пути. Она видит за два шага любую старую
    вершину x, так как A пересекает все сдвиги 2A−x.
    """
    from .free_wheel import _singer_marks

    q = 13 if n <= 207 and k == 17 else k - 1
    v = q * q + q + 1
    marks = _singer_marks(q)
    sums = [2 * x % v for x in marks]
    pos = [v - x if x % 2 else max(0, x - 1) for x in range(v)]
    rows = [set() for _ in range(n)]

    def connect(x, y):
        rows[x].add(y)
        rows[y].add(x)

    for x in range(v):
        for b in sums:
            y = (b - x) % v
            if x < y:
                connect(pos[x], pos[y])
    if q != 13:
        for x in marks:
            connect(v, pos[x])
    else:
        for i, x in enumerate((*_ARC[1 : n - v], 0), v):
            for b in sums:
                connect(i, pos[(b - x) % v])
            if i > v:
                connect(i - 1, i)
    return rows


def applicable(n: int, k: int) -> bool:
    """Сертификат диаметра два. На полное колесо правило не распространяется."""
    if not 3 <= k < n - 1 or n * k % 2:
        return False
    if k - 1 in (8, 16, 32, 64) and n == k * (k - 1) + 2:
        return True
    if k == 17 and 185 <= n <= 183 + len(_ARC):
        return True
    if n == 147 and 14 <= k <= 20:
        return True
    if k > 20 or n <= 2 * (k + 1):
        return False
    if n % 2 == 0 and (data := _CYCLIC.get(n // 2)):
        a, _, j, extra = data
        if k >= 2 * len(a) + len(j) + extra and n > 2 * (k + 1):
            return True
    return _plan(n, k) is not None


def chords(n: int, k: int) -> list[tuple[int, int]] | None:
    if not applicable(n, k):
        return None
    from .free_wheel import _complete, _modular_chords

    if n == 147:
        return _modular_chords(n, k, _MARKS)
    if (k - 1 in (8, 16, 32, 64) and n == k * (k - 1) + 2) or (k == 17 and 185 <= n <= 183 + len(_ARC)):
        return _complete(_projection(n, k), k)
    plan = _plan(n, k)
    return _complete(_rows(*plan) if plan else _cyclic(n // 2), k)


def edges(p):
    extra = chords(p.n, p.k)
    if not extra:
        return None
    return extra + [(x, (x + 1) % p.n) for x in range(p.n)]
