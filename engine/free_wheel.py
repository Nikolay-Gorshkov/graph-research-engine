"""Оценки диаметра при свободном выборе хорд без построения графа.

От классов колёс с ограничениями симметрии наследуем только верхние
оценки. Построение хорд отделено от вычисления границ.
"""

from collections import OrderedDict
from math import isqrt

from .free_clusters import cluster_chords, cluster_plan
from .free_model import Bound, Spec


def _binary_matching(n):
    """Паросочетание из теоремы 2.1, формула (2.1)."""
    if n < 6 or n % 2:
        raise ValueError("Для двоичного колеса нужно чётное N ≥ 6")
    m = n // 2
    t = m if m % 2 else m - 1
    chords = []
    for i in range(m):
        j = 2 * i % t
        if not i:
            j = t - 2
        elif i == t - 1:
            j = t % m
        x, y = 2 * i, 2 * j + 1
        chords.append((min(x, y), max(x, y)))
    return chords


def binary_chords(n: int, k: int = 3, *, opposite: bool = False) -> list[tuple[int, int]]:
    """Явная достройка двоичного колеса за O(NK), НИР v13, § 2.5.

    Флаг opposite задаёт дополнительное ограничение только для сравнений.
    Без него получаем свидетельство оценки _binary для всех 3 ≤ K ≤ N//2.
    """
    m = n // 2
    if not 3 <= k <= m or n * k % 2:
        raise ValueError("Для двоичной достройки нужны 3 ≤ K ≤ ⌊N/2⌋ и чётное NK")
    if opposite and (k < 5 or not k % 2):
        raise ValueError("Достройка с антиподами требует нечётного K ≥ 5")
    chords = _binary_matching(2 * m)
    if k == 3:
        return chords
    first = 1
    if opposite:
        # При нечётном m уже есть антипод E_{(m-1)/2} O_{m-1}.
        chords.extend((x, x + m) for x in range(m) if not m % 2 or x != m - 1)
        if m % 2:
            for side, root in enumerate(((m - 1) // 2, m - 1)):
                v = [2 * ((root + i) % m) + side for i in range(m)]
                chords.extend((min(x, y), max(x, y)) for x, y in ((v[0], v[1]), (v[0], v[-1])))
                chords.extend((min(x, y), max(x, y)) for x, y in zip(v[2:-1:2], v[3:-1:2]))
        else:
            chords.extend((x, x + 2) for x in range(2 * m) if x % 4 < 2)
        first = 2
    elif k % 2 == 0:
        # Полное паросочетание вне кубического графа.
        if m % 2:
            matching = [(3, 2 * m - 2)]  # O_1 и E_{m-1}
            for side, root in enumerate((m - 1, 1)):
                v = [2 * ((root + i) % m) + side for i in range(1, m)]
                matching.extend((min(x, y), max(x, y)) for x, y in zip(v[::2], v[1::2]))
            first = 2
        else:
            matching = [(x, x + m) for x in range(m)]
        if n % 2:
            # Ребро 0–(2m−1) уже заменено двумя рёбрами нового цикла.
            left = k // 2 - 1
            for x, y in matching:
                if left and x != 0 and y != 2 * m - 1:
                    chords.extend(((x, 2 * m), (y, 2 * m)))
                    left -= 1
                else:
                    chords.append((x, y))
        else:
            chords.extend(matching)
    for step in range(first, first + (k - (5 if opposite else 3)) // 2):
        for x in range(2 * m):
            y = (x + 2 * step) % (2 * m)
            chords.append((min(x, y), max(x, y)))
    return chords


def _binary(n):
    """Оценка из § 2.5 НИР v13, без выделения памяти под рёбра."""
    m = n // 2
    t = m if m % 2 else m - 1
    return 2 * (t - 1).bit_length() + 2 + 2 * (n % 2)


def _capacity(k, d):
    """Сколько вершин покрывает построение со смешанными основаниями."""
    s, opposite = divmod(k, 2)
    if d <= s:
        q, u = divmod(s, d)
        return (2 * q + 3) ** u * (2 * q + 1) ** (d - u - 1) * (2 * q + 1 + opposite)
    q, u = divmod(d - opposite, s)
    return (2 * q + 3) ** u * (2 * q + 1) ** (s - u) * (1 + opposite)


def _radix(n, k):
    """Оценка сверху для допустимого (N,K), обобщение docs/bounds.md §2.

    Пусть s=floor(K/2), r=K mod 2. Если d≤s, распределим s пар шагов
    поровну с округлением между d разрядами. Большие доли идут первыми.
    Если меньшие разряды покрыли [−a,a], очередные t пар ±j(2a+1)
    при 1≤j≤t увеличивают длину покрытия в 2t+1 раз за один шаг.
    Если d>s, распределим d−r ходов между s парами. В разряде с t
    ходами тот же множитель даёт одна пара ±(2a+1) за t повторений.
    Центры выше floor((N−1)/2) заменяем этим пределом. При первом таком
    сдвиге не появляется разрыва и достигается середина цикла (a≥1).
    Повторы удаляем и дополняем свободными парами. При r=1 ещё один
    интервал получается вокруг антипода, проходимого за один ход.
    В первом случае это интервал длины 2a+1 перед последним разрядом,
    во втором — длины всего уже полученного покрытия. Отсюда _capacity.
    """
    left, right = 0, 1
    while _capacity(k, right) < n:
        left, right = right, right * 2
    while right - left > 1:
        mid = (right + left) // 2
        if _capacity(k, mid) >= n:
            right = mid
        else:
            left = mid
    return right


def _ruler_width(n, k):
    """Длина начального отрезка разностной линейки, ноль вне области.

    Нужно K отметок от 0 до m=floor(N/2). Первые a отметок идут подряд,
    затем K−a промежутков длины от 1 до a. Вычитая из очередной отметки
    начальный отрезок, покрываем все положительные разности до m.

    Для обеих чётностей N достаточно m+1 ≤ a(K−a+1). При нечётном N
    соседние отметки образуют допустимые пары при любой чётности
    промежутков, см. _sum_chords. Правая часть максимальна при
    a=ceil((K+1)/2).
    """
    m = n // 2
    if k < 6 or m < k:
        return 0
    a = (k + 2) // 2
    return a if m + 1 <= a * (k - a + 1) else 0


def _wichmann(n, k):
    """Параметры полной линейки на [0, floor(N/2)] без перебора отметок.

    Saarela, Vanhatalo, doi:10.37236/13806, теорема 18. При r>=1 длина
    базовой линейки равна 4r(r+2)+3+(4r+3)s, число отметок 4r+s+3.
    Хвост до m заполняется промежутками до r+1. Достаточно проверить
    несколько r около sqrt(m/12) — минимума главной части 3r+m/(4r).
    Это только достаточный тест. При фиксированном r расход O(1)
    арифметических операций даже для очень больших N.
    """
    m = n // 2
    if k < 7 or not k <= m <= k * (k - 1) // 2:
        return None
    center = isqrt(m // 12)
    for r in range(max(1, center - 3), center + 4):
        length = 4 * r * (r + 2) + 3
        if length > m:
            break
        s, tail = divmod(m - length, 4 * r + 3)
        if 4 * r + s + 3 + (tail + r) // (r + 1) <= k:
            return r, s
    return None


def _wichmann_marks(m, k, r, s):
    marks = [0]
    for step, count in ((1, r), (r + 1, 1), (2 * r + 1, r), (4 * r + 3, s), (2 * r + 2, r + 1), (1, r)):
        for _ in range(count):
            marks.append(marks[-1] + step)
    while marks[-1] < m:
        marks.append(min(m, marks[-1] + r + 1))
    if len(marks) < k:
        occupied = set(marks)
        for x in range(m):
            if x not in occupied:
                marks.append(x)
                if len(marks) == k:
                    break
        marks.sort()
    return marks


def _sum_chords(n, k, a):
    """Колесо диаметра два по разностям отметок, ср. cpp/double_start.hpp.

    Соединяем различные x,y с суммой по модулю N из множества отметок
    (удвоенных при нечётном N). Для любой пары y−x есть разность отметок
    b−a, поэтому x и y соединены через a−x. При совпадении посредника
    с концом есть прямое ребро. Удвоение при нечётном N обратимо.

    Удаление петель снимает по единице степени у их вершин. При нечётном
    N это сами отметки. Попарно соединяем соседние отметки, включая 0–1.
    Их сумма < N, а середина не может быть отметкой. Цикл идёт по суммам
    2 и 0, замыкаясь этим ребром. При чётном N каждая чётная отметка 2x
    даёт петли в x и x+m. Корней x хотя бы два (0 и 1). Соединяем x с
    y+m для следующего корня y циклически. При x≠y суммы строго между
    m и 2m. Суммы 1 и 3 задают цикл 0,1,2,−1,4,−3,...,0.
    """
    m = n // 2
    marks = list(range(a))
    extra = m - (k - 1)
    for _ in range(k - a):
        inc = min(extra, a - 1)
        marks.append(marks[-1] + 1 + inc)
        extra -= inc

    return _marked_chords(n, marks)


def _marked_chords(n, marks, *, modular=False):
    """Заменяем петли и нумеруем вершины вдоль цикла, см. _sum_chords."""
    m = n // 2
    pos = [0] * n
    if n % 2:
        repairs = zip(marks[::2], marks[1::2])
        for i in range(1, m + 1):
            pos[2 * i], pos[n - 2 * i] = 2 * i - 1, 2 * i
        sums = [2 * x for x in marks]
    else:
        # У Вихмана при r=1 есть 0,1,3 и ещё чётная отметка в хвосте.
        # При r>=2 есть 0,1,2. Если нет 3, сдвинем всё на 1. Корней
        # по-прежнему хотя бы два (1 и корень из хвоста), а новые
        # суммы не меньше m+2 и потому не попадают в [1,m+1].
        if 3 not in marks:
            marks = [x + 1 for x in marks]
        roots = [x // 2 for x in marks if not x % 2]
        repairs = ((x, roots[(i + 1) % len(roots)] + m) for i, x in enumerate(roots))
        if modular:
            roots = roots + [x + m for x in roots]
            repairs = zip(roots[::2], roots[1::2])
        for i in range(0, n, 2):
            pos[i], pos[(1 - i) % n] = i, i + 1
        sums = marks

    chords = []

    def add(x, y):
        i, j = sorted((pos[x], pos[y]))
        if 1 < j - i < n - 1:
            chords.append((i, j))

    for b in sums:
        for x in range(n):
            y = (b - x) % n
            if x < y:
                add(x, y)
    for x, y in repairs:
        add(x, y)
    return chords


def _radix_chords(n, k, d=None):
    if d is None:
        d = _radix(n, k)
    s, opposite = divmod(k, 2)
    q, u = divmod(s, d) if d <= s else divmod(d - opposite, s)
    weight = 1
    steps = set()
    for i in range(min(s, d)):
        t = q + (i < u)
        for j in range(1, (t if d <= s else 1) + 1):
            steps.add(min(weight * j, (n - 1) // 2))
        weight *= 2 * t + 1
    for j in range(1, (n + 1) // 2):
        if len(steps) == s:
            break
        steps.add(j)
    steps.remove(1)
    chords = []
    for j in sorted(steps):
        for x in range(n):
            y = (x + j) % n
            chords.append((min(x, y), max(x, y)))
    if opposite:
        chords.extend((x, x + n // 2) for x in range(n // 2))
    return chords


def _clique_count(n, k):
    """Достаточное число клик для диаметра три, 0 вне доказанной области.

    Разбиваем N вершин на h почти равных клик. Для каждой пары клик
    проводим одно ребро. От каждой клики размера t уходит h−1 концов,
    распределённых поровну с округлением между t вершинами. Хватает
    t(K+1−t) ≥ h−1. Если N=t(t(K+1−t)+1), добор вообще не нужен.
    Эта кубическая функция максимальна около t=2(K+1)/3.
    Равные группы с одним ребром на пару известны как Dragonfly
    (Kim et al., ISCA 2008, рис. 3, без терминалов). Здесь нужны
    также неравные группы, заданный гамильтонов цикл и точная степень.

    Осталось D единиц дефицита, не более B у одной вершины. Число D
    чётно по лемме о рукопожатиях. При D>2(K+1)B можно всегда завершить
    построение. Если две недостающие единицы x,y (возможно x=y)
    нельзя соединить напрямую и прямой добор исчерпан, все вершины
    вне замкнутой окрестности x уже насыщены. Из них выходит не менее
    D−(K+1)B ориентированных добавленных рёбер. В замкнутую окрестность
    y входит не более (K+1)B, поэтому найдётся uv с u вне первой и v
    вне второй. Заменяем uv на xu,yv. Исходные рёбра не затронуты.
    """
    if n < k * k - 1 or n > (k + 1) ** 3 or (k <= 5 and n == k * k - 1):
        return 0
    for delta in (0, 1, -1, 2, -2):
        size = 2 * (k + 1) // 3 + delta
        h = (n + size - 1) // size
        t, r = divmod(n, h)
        if h < 3 or t < 2:
            continue
        sizes = [(t, h - r)] + ([(t + 1, r)] if r else [])
        if any(u * (k + 1 - u) < h - 1 for u, _ in sizes):
            continue
        deficit = sum(count * u * (k + 1 - u) for u, count in sizes) - h * (h - 1)
        largest = max(k + 1 - u - (h - 1) // u for u, _ in sizes)
        if not deficit or deficit > 2 * (k + 1) * largest:
            return h
    return 0


def _clique_chords(n, k, h):
    """Первые и последние вершины соседних клик соединены ребром цикла."""
    t, r = divmod(n, h)
    parts = [range(i * t + min(i, r), (i + 1) * t + min(i + 1, r)) for i in range(h)]
    rows = [set(part) - {x} for part in parts for x in part]

    def endpoint(i, j):
        # Предыдущая клика получает первый номер, следующая — последний.
        index = (j - i) % h
        return parts[i][0 if index == h - 1 else (-index) % len(parts[i])]

    for i in range(h):
        for j in range(i):
            x, y = endpoint(i, j), endpoint(j, i)
            rows[x].add(y)
            rows[y].add(x)
    return _complete(rows, k)


def _complete(rows, k):
    """Добор при D=0 или D>2(K+1)B, доказательство в _clique_count."""
    n = len(rows)
    remaining = OrderedDict((x, k - len(row)) for x, row in enumerate(rows) if len(row) < k)
    extra = [set() for _ in range(n)]

    def add(x, y):
        for a, b in ((x, y), (y, x)):
            rows[a].add(b)
            extra[a].add(b)

    while remaining:
        x = next(iter(remaining))
        y = next((v for v in remaining if v != x and v not in rows[x]), None)
        if y is not None:
            add(x, y)
        else:
            # Достаточно, что исчерпан прямой добор из x.
            y = x if remaining[x] > 1 else next(v for v in remaining if v != x)
            u, v = next(
                (a, b)
                for a in range(n)
                if a != x and a not in rows[x]
                for b in extra[a]
                if b != y and b not in rows[y]
            )
            rows[u].remove(v)
            rows[v].remove(u)
            extra[u].remove(v)
            extra[v].remove(u)
            add(x, u)
            add(y, v)
        for a in (x, y):
            remaining[a] -= 1
            if not remaining[a]:
                del remaining[a]
    return [(x, y) for x, row in enumerate(rows) for y in row if 1 < y - x < n - 1]


# Короткие сертификаты совершенных разностных множеств. Тройка
# (f,g,a) задаёт рекурсию x[i+3]=g*x[i]+a*x[i+1] над полем порядка q.
# Для простого q вычисления идут по модулю q. Иначе g=p кодирует X,
# f кодирует правую часть равенства X^e=f(X), q=p^e. Проверка нужна
# только для самих разностей, без предположений о примитивности.
# fmt: off
_SINGER = {
    5:(0,2,1), 7:(0,5,2), 8:(3,2,1), 9:(4,3,1), 11:(0,2,2), 13:(0,2,7),
    16:(3,2,2), 17:(0,3,1), 19:(0,2,10), 23:(0,5,2), 25:(8,5,1), 27:(5,3,6),
    29:(0,2,9), 31:(0,3,1), 32:(5,2,6), 37:(0,2,1), 41:(0,6,5), 43:(0,3,2),
    47:(0,5,1), 49:(11,7,7), 53:(0,2,4), 59:(0,2,6), 61:(0,2,2), 64:(3,2,6),
    67:(0,2,8), 71:(0,7,2), 73:(0,5,4), 79:(0,3,2), 81:(4,3,2),
}
# fmt: on


def _singer_marks(q):
    f, g, a = _SINGER[q]

    def add(x, y):
        if not f:
            return (x + y) % q
        value = 0
        power = 1
        while power < q:
            value += ((x % g + y % g) % g) * power
            x, y = x // g, y // g
            power *= g
        return value

    def multiply(x, y):
        if not f:
            return x * y % q
        result = 0
        while y:
            for _ in range(y % g):
                result = add(result, x)
            high, x = divmod(x * g, q)
            for _ in range(high):
                x = add(x, f)
            y //= g
        return result

    marks = []
    x, y, z = 0, 0, 1
    for i in range(q * q + q + 1):
        if not x:
            marks.append(i)
        x, y, z = y, z, add(multiply(x, g), multiply(y, a))
    return marks


def _singer_order(n, k):
    """Копирование в графе Зингера, ср. cpp/double_start.hpp, enlarged.

    Пусть d=q+1, v=q²+d, s=N−v, t=K−d. По теореме Зингера
    (doi:10.2307/1990067) для степени простого q есть множество A
    из d вычетов по модулю v с каждой ненулевой разностью ровно раз.
    Сдвигом обеспечиваем 0,1∈A. В графе сумм B=2A расстояния ≤2.
    Путь 0,2,−2,4,−4,…,1 идёт по суммам 0 и 2. При s=0 замыкаем
    ребром 0–1. Если ещё и t=0, все вершины с петлями (ровно A)
    разбиваем на пары, включая 0–1. Свободно любое ребро между ними,
    так как равенство x+y=2a при x≠y противоречит уникальности разностей.

    Иначе копия метки x соединяется со всеми d старыми вершинами B−x.
    Общий старый сосед либо прямое ребро сохраняют все расстояния ≤2.
    При z,z+1∈B одной копии z хватает для замыкания пути. Для s≥2
    вставляем цепь копий, первая имеет метку 1, последняя 0. Такие
    копии есть в периоде z+1−B. За период каждая старая вершина
    получает ≤2 рёбер (сумма однозначно задаёт неупорядоченную пару
    в B). При нечётном t разрешена ещё одна копия сверх floor(t/2)
    периодов, она даёт каждой вершине ≤1 ребра.

    На старых вершинах было vd−d единиц степени. Добавляем 2sd
    единиц на стыках и 2(s−1) в цепи при s>0, иначе две для 0–1.
    Макс. дефицит ≤t+1. Дальше достаточно условия _complete.
    """
    if k < 6 or n > k * k or n < 31:
        return None
    limit = (isqrt(4 * n - 3) - 1) // 2
    # Сертификаты покрывают все размеры выдачи графа. За ними
    # используем теорему также для степеней двойки любого порядка.
    q = (
        limit
        if limit > 81 and not limit & (limit - 1)
        else next((j for j in reversed(_SINGER) if j <= limit), None)
    )
    if q is None:
        return None
    d = q + 1
    v = q * q + d
    s, t = n - v, k - d
    if t < 0 or s > (t // 2) * d + t % 2:
        return None
    if not s and not t:
        return q
    deficit = n * k - v * d + d - 2 * s * d - 2 * (s - 1 if s else 1)
    if deficit == 0 or deficit > 2 * (k + 1) * (t + 1):
        return q
    return None


def _singer_chords(n, k, q):
    marks = _singer_marks(q)
    v = q * q + q + 1
    s = n - v
    if not s and k == q + 1:
        return _marked_chords(n, marks)
    sums = [2 * x % v for x in marks]
    pos = [v - x if x % 2 else max(0, x - 1) for x in range(v)]
    rows = [set() for _ in range(n)]

    def add(x, y):
        rows[x].add(y)
        rows[y].add(x)

    for x in range(v):
        for b in sums:
            y = (b - x) % v
            if x < y:
                add(pos[x], pos[y])
    if not s:
        add(0, v - 1)
    else:
        z = next(x for x in sums if (x + 1) % v in sums)
        period = [1, 0] + [x for b in sums if (x := (z + 1 - b) % v) > 1]
        copies = [period[i % len(period)] for i in range(s)]
        if s == 1:
            copies = [z]
        else:
            copies[1], copies[-1] = copies[-1], copies[1]
        for i, x in enumerate(copies, v):
            for b in sums:
                add(i, pos[(b - x) % v])
            if i > v:
                add(i - 1, i)
    return _complete(rows, k)


def _modular(n, k):
    """Конечные сертификаты из _BASES, не эвристическая оценка.

    Все отметки различны, их разности покрывают Z_N. Для нечётного N
    имеются 0,1 и используем удвоенные отметки, для чётного имеются 1,3.
    Упорядоченные по возрастанию корни петель соединены попарно,
    суммы новых рёбер не входят в старые. Эти три конечных условия
    проверяются независимо в test_modular_certificates. Дальше применимо
    доказательство _sum_chords. Если нужны ещё B=K−|A| соседей, то
    D=NB>2(K+1)B гарантирует добор без удаления рёбер.
    """
    a = _BASES.get(n)
    if a and (len(a) == k or (len(a) < k and n > 2 * (k + 1))):
        return a
    return None


def _modular_chords(n, k, marks):
    chords = _marked_chords(n, marks, modular=True)
    if k == len(marks):
        return chords
    rows = [{(i - 1) % n, (i + 1) % n} for i in range(n)]
    for x, y in chords:
        rows[x].add(y)
        rows[y].add(x)
    return _complete(rows, k)


def wheel_chords(n: int, k: int) -> list[tuple[int, int]]:
    """Допустимый старт без перебора. Не обязан достигать лучшей из оценок."""
    if not 3 <= k < n or n * k % 2:
        raise ValueError("Для колеса нужны 3 ≤ K < N и чётное NK")
    if k == 3:
        if n <= 12:
            return [(x, x + n // 2) for x in range(n // 2)]
        if n == 14:
            return [tuple(sorted((x, (x + 5) % n))) for x in range(0, n, 2)]
        return binary_chords(n)
    a = _ruler_width(n, k)
    if a:
        return _sum_chords(n, k, a)
    if (params := _wichmann(n, k)) is not None:
        return _marked_chords(n, _wichmann_marks(n // 2, k, *params))
    if (q := _singer_order(n, k)) in _SINGER:
        return _singer_chords(n, k, q)
    if marks := _modular(n, k):
        return _modular_chords(n, k, marks)
    if h := _clique_count(n, k):
        return _clique_chords(n, k, h)
    if cluster_plan(n, k):
        return cluster_chords(n, k)
    d = _radix(n, k)
    if k <= n // 2 and _binary(n) < d:
        return binary_chords(n, k)
    return _radix_chords(n, k, d)


def _cubic(n):
    """Конечные свидетельства docs/wheel36.md и три малых построения.

    Для N=10 диаметр два потребовал бы равенства в оценке Мура, значит,
    циклов длины 3, 4 нет. Все хорды имеют длину 4 или 5 вдоль окружности.
    По чётности пяти чётных вершин нужна хорда 0–5 с точностью до поворота.
    Хорды 1–5 и 6–0 заняты по концам, а 1–6 образует цикл длины четыре
    с 0–5. Остаются 1–7 и 6–2, снова цикл длины четыре. Для N≤12 сверху
    хватает противоположных хорд. При N=14 сдвиги 0,−1,2 между долями
    покрывают разностями все остатки по модулю 7, поэтому хватает трёх шагов.
    """
    if n <= 14:
        d = 1 if n == 4 else 2 if n <= 8 else 3
        return Bound(d, d, "Малое кубическое колесо, НИР v12 §2.2 и условие Мура")
    if n <= 64 or n == 70:
        d = 3 if n <= 20 else 4 if n <= 38 else 5
        proof = "граница Мура"
        if n == 22:
            proof = "спектральный запрет равенства Мура"
        elif 40 <= n <= 46:
            proof = "оценка Бюзе n(3,4)=38"
        return Bound(d, d, f"Кубическое колесо, {proof} и конструкция docs/wheel36.md")
    if n in (96, 98, 100, 102, 104, 108, 110, 132, 192, 196, 200, 208):
        d = 6 if n <= 132 else 7
        return Bound(d, d, "Граница Мура и кубическое колесо из docs/wheel36.md")
    if n <= 132:
        return Bound(None, 6 if n <= 88 else 7, "Кубическое колесо из docs/wheel36.md")
    return None


def _de_bruijn(n, k):
    """Достройка графа де Брёйна с сохранением цикла.

    От каждого i проведём рёбра к bi+j по модулю N, 0≤j<b. Входящих
    дуг тоже b, поскольку bi+j пробегает целые от нуля до bN−1 по разу.
    Забудем ориентацию, петли и повторы, добавим исходный цикл. Степень
    не выше h=2b+2. За d ходов можно получить любой остаток из отрезка
    [b^d i, b^d(i+1)−1] (петли пропускаем), поэтому достаточно b^d≥N.

    Доберём рёбра до максимального числа при степенях ≤K. Если остались
    дефициты, выберем две недостающие единицы у x,y (возможно x=y).
    Любая из ≥N−K вершин u вне замкнутой окрестности x насыщена и имеет
    ≥K−h добавленных рёбер. Когда (N−K)(K−h)≥K², одно из них uv ведёт
    за пределы замкнутой окрестности y, иначе она принимала бы ≥K² дуг
    при сумме степеней <K². Заменив uv на xu,yv, противоречим максимуму.
    """
    spare = (k * k + n - k - 1) // (n - k)
    b = (k - 2 - spare) // 2
    if b < 2:
        return None
    d, size = 1, b
    while size < n:
        size *= b
        d += 1
    return d


def _strict_moore(n, k):
    """Запреты у границы Мура, в том числе за пределами малых графов."""
    defect = k * k + 1 - n
    if defect == 2 and 6 <= k <= 50:
        return Bound(3, None, "Дефект два, Conde и Gimbert, doi:10.1016/j.disc.2008.09.017")
    if defect == 1 or (defect == 0 and k not in (3, 7, 57)):
        return Bound(3, None, "Запрет диаметра два при дефекте ноль или один, GRE moore_two")
    if defect >= 0 or (n - 1) % k:
        return None
    # M(k,d)=N тогда и только тогда, когда (N−1)(k−2)/k+1=(k−1)^d.
    # Для d>=3 и k>2 равенство невозможно по теореме Дамерелла.
    power = (n - 1) // k * (k - 2) + 1
    low, high = 3, power.bit_length() // ((k - 1).bit_length() - 1)
    while low <= high:
        d = (low + high) // 2
        value = (k - 1) ** d
        if value == power:
            return Bound(d + 1, None, "Графов Мура при D≥3 и K≥3 нет, doi:10.1017/S0305004100048015")
        if value < power:
            low = d + 1
        else:
            high = d - 1
    return None


def wheel_bounds(p: Spec) -> list[Bound]:
    """Дополнительные границы для колеса. Общая оценка Мура применяется отдельно."""
    if p.stage != 1:
        raise ValueError("Для колеса нужен первый этап")
    n, k = p.n, p.k
    if k == n - 1:
        return [Bound(1, 1, "Полное колесо")]
    bounds = []
    if (stronger := _strict_moore(n, k)) is not None:
        bounds.append(stronger)
    if k == 3:
        small = _cubic(n)
        if small:
            bounds.append(small)
    elif (k == 4 and n <= 15) or (k == 5 and n <= 24):
        bounds.append(Bound(2, 2, "Малое колесо, конструкции cpp/search_start.hpp и double_start.hpp"))
    if _ruler_width(n, k):
        bounds.append(Bound(2, 2, "Разностная линейка и замена петель, engine/free_wheel.py"))
    elif _wichmann(n, k) is not None:
        bounds.append(Bound(2, 2, "Полная линейка Вихмана и замена петель, doi:10.37236/13806"))
    elif _singer_order(n, k) is not None:
        bounds.append(Bound(2, 2, "Граф сумм Зингера с копиями и точным добором, engine/free_wheel.py"))
    elif _modular(n, k):
        bounds.append(Bound(2, 2, "Конечный разностный базис, engine/free_wheel.py, _BASES"))
    if bounds and bounds[-1].lo == bounds[-1].hi:
        return bounds
    if 4 <= k <= 10 and n > k * k + 1:
        from . import free_wheel_rows

        if cert := free_wheel_rows.certificate(n, k):
            d, r, _ = cert
            reason = f"Граница Мура и циклические сдвиги по рядам (r={r}), НИР v13 §2.5"
            bounds.append(Bound(d, d, reason, free_wheel_rows.edges))
            return bounds
    if k <= n // 2:
        bounds.append(Bound(None, _binary(n), "Двоичное колесо и достройка, НИР v13 §§2.2, 2.5"))
    if k > 3:
        if _clique_count(n, k):
            bounds.append(Bound(None, 3, "Почти равные клики и по одному ребру между каждыми двумя"))
        elif cluster_plan(n, k):
            bounds.append(Bound(None, 3, "Группы клик с переподключением рёбер удалённых вершин"))
        d = _de_bruijn(n, k)
        if d is not None:
            bounds.append(Bound(None, d, "Граф де Брёйна с циклом и добором рёбер"))
        d = _radix(n, k)
        bounds.append(Bound(2, d, "Разрядные шаги по циклу, обобщение docs/bounds.md §2"))
    return bounds


# Конечные разностные базисы, найденные заранее отжигом по числу
# непокрытых вычетов. Все данные для независимой проверки приведены
# явно. Во время решения нет ни запуска отжига, ни подбора пар.
# fmt: off
_BASES = {
    24: (1, 3, 5, 16, 17, 22),
    25: (0, 1, 7, 9, 12, 22),
    26: (1, 3, 9, 10, 14, 24),
    27: (0, 1, 8, 11, 13, 17),
    28: (1, 3, 8, 19, 22, 23),
    32: (1, 3, 4, 11, 16, 20, 22),
    34: (1, 2, 3, 8, 16, 25, 32),
    36: (1, 3, 13, 19, 22, 26, 27),
    40: (0, 1, 3, 8, 17, 18, 31, 37),
    41: (0, 1, 15, 17, 24, 28, 31, 36),
    42: (1, 3, 10, 21, 22, 24, 29, 39),
    43: (0, 1, 3, 8, 28, 30, 32, 34),
    46: (0, 1, 3, 4, 9, 14, 19, 26),
    47: (0, 1, 7, 9, 12, 25, 35, 39),
    48: (1, 3, 4, 9, 19, 28, 35, 39),
    49: (0, 1, 4, 6, 22, 30, 37, 39),
    50: (0, 1, 3, 9, 14, 24, 34, 46),
    51: (0, 1, 5, 8, 18, 20, 29, 45),
    52: (1, 3, 16, 23, 24, 34, 38, 47, 50),
    54: (1, 3, 7, 20, 29, 30, 34, 37, 46),
    56: (0, 1, 3, 7, 11, 31, 40, 45, 46),
    60: (1, 2, 3, 6, 13, 16, 22, 31, 39),
    62: (0, 1, 3, 11, 26, 30, 35, 42, 48),
    65: (0, 1, 4, 10, 11, 21, 34, 47, 61, 63),
    66: (1, 3, 6, 12, 16, 31, 38, 39, 51, 55),
    67: (0, 1, 2, 6, 13, 15, 25, 30, 33, 51),
    68: (1, 3, 7, 24, 27, 34, 41, 42, 53, 66),
    69: (0, 1, 2, 9, 14, 26, 32, 49, 67, 68),
    70: (1, 3, 4, 18, 38, 41, 45, 50, 57, 63),
    71: (0, 1, 24, 30, 35, 50, 53, 55, 58, 62),
    75: (0, 1, 8, 10, 14, 41, 46, 59, 61, 64),
    76: (1, 3, 19, 32, 38, 51, 52, 62, 70, 74),
    77: (0, 1, 9, 25, 31, 58, 60, 63, 65, 67),
    78: (1, 3, 7, 19, 28, 29, 42, 61, 68, 76),
    79: (0, 1, 6, 9, 24, 26, 28, 38, 49, 72),
    84: (1, 3, 5, 26, 41, 47, 54, 55, 65, 73, 82),
    85: (0, 1, 6, 17, 21, 28, 35, 38, 40, 61, 74, 82),
    88: (0, 1, 3, 14, 27, 39, 43, 60, 73, 80, 83),
    90: (1, 2, 3, 28, 29, 39, 62, 71, 74, 78, 86),
    102: (1, 3, 16, 19, 31, 36, 42, 45, 46, 65, 96, 97),
    103: (0, 1, 12, 19, 21, 27, 50, 57, 82, 87, 91, 101),
    104: (1, 2, 3, 5, 22, 32, 54, 59, 67, 82, 93, 100),
    105: (0, 1, 14, 19, 45, 54, 58, 61, 73, 75, 81, 95),
    106: (1, 3, 17, 21, 27, 57, 60, 61, 72, 80, 89, 102),
    107: (0, 1, 7, 11, 19, 20, 34, 45, 48, 50, 51, 72),
    108: (1, 3, 8, 16, 17, 27, 48, 54, 57, 77, 81, 99),
    109: (0, 1, 5, 22, 28, 35, 37, 47, 61, 79, 90, 106),
    110: (1, 3, 4, 19, 24, 36, 40, 55, 64, 81, 91, 100, 106),
    112: (1, 3, 14, 47, 56, 59, 64, 78, 79, 85, 99, 103),
    113: (0, 1, 11, 19, 24, 26, 33, 35, 55, 69, 84, 102, 107, 111),
    116: (1, 2, 3, 5, 35, 45, 46, 65, 83, 90, 95, 104, 111),
    118: (0, 1, 3, 7, 20, 25, 39, 51, 60, 66, 76, 89, 110),
    120: (1, 3, 20, 32, 33, 44, 48, 54, 68, 88, 91, 96, 114),
    122: (1, 3, 14, 16, 28, 35, 36, 41, 45, 52, 82, 97, 100),
    123: (0, 1, 3, 7, 13, 17, 22, 46, 52, 58, 63, 78, 86, 105),
    124: (1, 3, 6, 11, 23, 28, 32, 43, 47, 95, 96, 102, 109),
    125: (0, 1, 4, 32, 53, 55, 62, 67, 69, 82, 84, 93, 101, 119),
    126: (1, 3, 5, 16, 42, 47, 50, 59, 64, 74, 75, 104, 110, 124),
    127: (0, 1, 2, 16, 24, 35, 47, 53, 73, 83, 90, 111, 115, 124),
    130: (1, 3, 9, 14, 23, 29, 47, 50, 54, 69, 79, 80, 96, 119),
    131: (0, 1, 7, 23, 24, 46, 58, 102, 107, 112, 114, 117, 122, 127),
    132: (1, 3, 14, 26, 41, 46, 47, 76, 80, 94, 97, 102, 104, 113),
    146: (1, 3, 11, 14, 29, 41, 48, 73, 82, 96, 97, 102, 114, 118),
    148: (1, 3, 9, 12, 22, 27, 41, 63, 67, 79, 101, 102, 105, 112, 132),
    150: (0, 1, 3, 13, 24, 41, 50, 76, 84, 89, 96, 118, 121, 132, 147),
    152: (1, 3, 14, 17, 24, 33, 44, 51, 67, 68, 69, 73, 130, 138, 143),
    154: (1, 3, 4, 7, 17, 24, 25, 36, 45, 61, 76, 102, 110, 115, 128),
    156: (1, 3, 18, 23, 38, 43, 52, 59, 70, 114, 120, 121, 124, 133, 151),
    160: (1, 3, 6, 10, 14, 26, 32, 33, 47, 68, 74, 85, 89, 113, 123),
    166: (1, 3, 5, 17, 26, 29, 37, 67, 73, 74, 79, 113, 132, 140, 150, 154),
    167: (0, 1, 18, 21, 31, 34, 46, 48, 53, 57, 97, 102, 124, 126, 130, 138),
    168: (1, 3, 15, 28, 35, 36, 54, 73, 81, 90, 96, 112, 119, 155, 159, 166),
    169: (0, 1, 9, 15, 40, 58, 68, 74, 94, 115, 122, 124, 141, 146, 157, 166),
    170: (1, 2, 3, 21, 62, 73, 79, 84, 98, 103, 107, 110, 111, 119, 129, 158),
    171: (0, 1, 5, 10, 33, 39, 57, 68, 70, 116, 118, 132, 144, 151, 159, 168),
    172: (1, 3, 12, 44, 47, 57, 58, 63, 70, 81, 110, 125, 142, 145, 146, 167),
    173: (0, 1, 7, 25, 40, 43, 45, 75, 92, 102, 104, 118, 129, 133, 152, 165),
    174: (1, 3, 11, 20, 27, 28, 33, 34, 38, 74, 77, 86, 95, 115, 130, 143),
    175: (0, 1, 2, 8, 12, 24, 36, 39, 67, 76, 81, 99, 129, 131, 150, 170),
    176: (1, 3, 6, 21, 29, 39, 50, 51, 85, 94, 101, 111, 125, 138, 157, 173),
    177: (0, 1, 2, 3, 6, 37, 69, 77, 105, 107, 119, 134, 158, 160, 162, 167),
    178: (1, 3, 31, 50, 66, 91, 92, 99, 112, 122, 126, 136, 141, 158, 170, 176),
    212: (1, 3, 7, 8, 22, 37, 39, 45, 53, 65, 81, 92, 102, 105, 114, 153, 178, 195),
    213: (0, 1, 18, 35, 37, 47, 61, 76, 84, 113, 129, 142, 151, 157, 162, 183, 206, 210),
    214: (1, 3, 4, 14, 33, 54, 75, 76, 80, 96, 135, 147, 165, 170, 184, 193, 203, 211),
    215: (0, 1, 4, 26, 44, 46, 52, 55, 62, 67, 68, 82, 99, 101, 139, 151, 156, 191),
    218: (1, 3, 11, 28, 31, 47, 59, 63, 70, 81, 108, 110, 136, 145, 150, 151, 175, 208),
    219: (0, 1, 2, 14, 21, 26, 37, 63, 97, 108, 118, 130, 136, 145, 168, 176, 186, 216),
    232: (1, 2, 3, 7, 30, 38, 46, 53, 68, 93, 106, 123, 126, 152, 168, 181, 200, 221, 224),
    234: (1, 3, 26, 39, 78, 87, 94, 95, 105, 113, 117, 122, 125, 132, 146, 175, 189, 195, 203),
    236: (1, 3, 32, 41, 47, 48, 53, 79, 81, 148, 152, 171, 175, 196, 207, 214, 217, 226, 231),
    238: (1, 3, 4, 26, 38, 45, 58, 65, 71, 75, 116, 120, 130, 176, 199, 207, 214, 223, 228),
    239: (0, 1, 12, 16, 24, 29, 43, 57, 63, 65, 96, 105, 112, 115, 133, 165, 181, 190, 209, 225),
    240: (1, 3, 14, 15, 22, 29, 38, 44, 54, 65, 69, 117, 134, 135, 137, 180, 184, 192, 218, 236),
    241: (0, 1, 44, 48, 62, 65, 71, 73, 79, 101, 111, 137, 156, 161, 188, 193, 201, 208, 217, 230),
    242: (1, 3, 20, 30, 65, 83, 95, 102, 103, 108, 116, 119, 134, 163, 164, 168, 182, 186, 205, 214),
    243: (0, 1, 6, 13, 20, 35, 50, 55, 109, 135, 143, 154, 157, 167, 182, 188, 200, 227, 229, 240),
    244: (1, 3, 9, 12, 30, 35, 43, 73, 88, 91, 95, 137, 150, 174, 181, 200, 217, 218, 228, 233),
    245: (0, 1, 18, 28, 30, 35, 38, 41, 44, 48, 71, 83, 103, 108, 122, 146, 174, 196, 217, 232),
    256: (1, 3, 7, 34, 54, 74, 96, 97, 109, 112, 123, 133, 135, 140, 141, 174, 179, 200, 209, 238),
}
# fmt: on
