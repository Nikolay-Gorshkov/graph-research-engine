"""Переходы степени 2≤L<W−1 с диаметром от двух до четырёх.

В полном основании достаточно одного ребра на пару слоёв. Если основание
содержит остовный K_{a,b}, достаточно четырёх рёбер с разными парами
цветов. Выбираем их концы противоположных цветов по отношению к целям
и тратим не более одного внутреннего шага в каждом слое.

На W слоях используем разбиение полного графа на паросочетания при чётном
W или на циклические 2-факторы при нечётном. Построения по факторам линейны
по размеру ответа. Для малых задач дополнительно проверяем схемы, инвариантные
при сдвиге слоёв. Отсутствие конструкции не исключает других решений.
"""

from functools import lru_cache, reduce
from itertools import combinations
from math import gcd
from operator import or_

from . import unequal_groups


def _factor(w, index):
    """Один фактор разбиения пар слоёв, каждое ребро встречается один раз."""
    if w % 2:
        for i in range(w):
            yield i, (i + index + 1) % w
    else:
        yield w - 1, index
        for i in range(1, w // 2):
            yield (index - i) % (w - 1), (index + i) % (w - 1)


def _arc(n, i, j, x, y):
    """Ребро между x в слое i и y в слое j в сквозной нумерации."""
    a, b = n * i + x, n * j + y
    return (a, b) if a < b else (b, a)


def _single(n, w, l, vertices):
    """При полном основании покрывает все пары, если NL≥W−1.

    У локальных номеров последовательные блоки факторов по кругу, без повторов
    внутри блока. Если W и L нечётны, осталось по одному ребру на вершину.
    Тогда номеров чётное число, и каждая пара номеров покрывает одну следующую
    длину по слоям ориентированным паросочетанием между этими номерами.
    """
    degree = 1 + w % 2
    count = (w - 1) // degree
    block, rest = divmod(l, degree)
    for pos, x in enumerate(vertices):
        for offset in range(block):
            for i, j in _factor(w, (pos * block + offset) % count):
                yield _arc(n, i, j, x, x)
    if rest:
        for pos in range(0, len(vertices), 2):
            index = (len(vertices) * block + pos // 2) % count
            for i, j in _factor(w, index):
                yield _arc(n, i, j, vertices[pos], vertices[pos + 1])


def _two_colors(n, w, l, left, right):
    """Покрывает четыре пары цветов, если min(a,b)L≥2(W−1).

    В первом проходе по факторам сохраняем цвета, во втором меняем местами.
    При нечётных W,L полных блоков хватает на первый проход. Каждую недостающую
    длину второго покрываем двумя паросочетаниями противоположных направлений
    на разных парах номеров. Их хватает из 2·(2·count−q·block) ≤ q.
    """
    if len(left) > len(right):
        left, right = right, left
    q = len(left)
    degree = 1 + w % 2
    count = (w - 1) // degree
    block, rest = divmod(l, degree)
    missing = max(0, 2 * count - q * block)
    for pos, (x, y) in enumerate(zip(left, right)):
        for slot in range(pos * block, (pos + 1) * block):
            a, b = (x, y) if slot < count else (y, x)
            for i, j in _factor(w, slot % count):
                yield _arc(n, i, j, x, a)
                yield _arc(n, i, j, y, b)
        if rest:
            # Любая недостающая длина ещё не использована в этом блоке
            # для смены цветов. Для остальных берём первую вне блока.
            index = (q * block + pos // 2 if pos < 2 * missing else (pos + 1) * block) % count
            a, b = (x, y) if pos % 2 == 0 else (y, x)
            for i, j in _factor(w, index):
                yield _arc(n, i, j, a, b)
    yield from _single(n, w, l, right[q:])


def _odd_two(n, w, l):
    """Диаметр два для полного основания, нечётных W,L и N(W−1−L)≤W−1.

    Пара номеров x,y получает отдельный блок из t=W−1−L длин. На каждой
    знаковой длине d блока оставляем только x_i—y_{i+d}. Поэтому нет прямого
    перехода лишь у y_i и x_{i+d}. Они имеют общего соседа x_{i−e}, если
    e в блоке, а сумма d+e даёт ненулевую длину вне блока.

    В первом блоке годится e=t, так как 2t≤(W−1)/2. В остальных при t>1
    берём e противоположного знака, тогда 0<|d+e|<t. При t=1 годится e=d,
    кроме 3d=W. Там меняем номера на длине 1, общий сосед x_{i+1} при d≥3.
    """
    t = w - 1 - l
    for x in range(0, n, 2):
        start = x // 2 * t + 1
        for d in range(1, (w + 1) // 2):
            for i, j in _factor(w, d - 1):
                if start <= d < start + t:
                    if start > 1 and t > 1 and d == start:
                        i, j = j, i
                    yield _arc(n, i, j, x, x + 1)
                else:
                    swap = int(t == 1 and 3 * start == w and d == 1)
                    yield _arc(n, i, j, x, x + swap)
                    yield _arc(n, i, j, x + 1, x + 1 - swap)


def _paired_shifts(n, w):
    """При чётном W и L=W−2 даёт диаметр два до N=(W−1)(W−2).

    Группа g≤W−2 номеров пропускает одно паросочетание на слоях. Между
    остальными слоями она переходит биекциями. Для двух пар A,B сдвиги
    на рёбрах A_i→B_j образуют матрицу [[0,2q+1],[−2p,2q−2p]].
    Разности строк дают 2p и 2p+1 для достижения A_1 из A_0 через B.
    Разности столбцов дают 2q+1 и 2q для обратной задачи внутри B.
    Индексы остальных пар относительно каждой пробегают 0,...,W/2−2,
    так что все остатки по модулю g реализуются за два перехода.
    """
    for group in range(w - 1):
        labels = range(group, n, w - 1)
        pairs = list(_factor(w, group))
        for a, b in combinations(range(len(pairs)), 2):
            p, q = b - 1, a
            for i, shifts in zip(pairs[a], ((0, 2 * q + 1), (-2 * p, 2 * q - 2 * p))):
                for j, shift in zip(pairs[b], shifts):
                    for t, x in enumerate(labels):
                        yield _arc(n, i, j, x, labels[(t + shift) % len(labels)])


def _cycle(w, group):
    """Цикл Уэлекки с порядком ∞, a, a−1, a+1, a−2, a+2, ... по модулю W−1.

    Суммы концов конечных рёбер равны 2a−1 или 2a. Для a от нуля до
    ⌊(W−1)/2⌋−1 эти классы не пересекаются, как и пары соседей ∞.
    """
    return [w - 1] + [(group + (i // 2 if not i % 2 else -(i + 1) // 2)) % (w - 1) for i in range(w - 1)]


def _cycle_shifts(n, w):
    """При нечётном W и L=W−2 даёт диаметр два до N=(W−1)(W−3).

    Разбиваем K_W на гамильтоновы циклы Уэлекки. На каждый выделяем
    две группы по g≤W−3 номеров и нумеруем слои вдоль цикла. На длине 1
    есть только переход A_i→B_{i+1}. На длине d≥2 при нечётном d меняем
    группу, при чётном сохраняем. Пусть u_d,v_d сдвиги от A,B.

    Нет прямого выхода только у B_i и A_{i+1}. Путь через i+d даёт сдвиг
    v_d−u_{d−1}=2d−4. Через i−(d−1) получаем u_d−u_{d−1} при чётном d,
    v_d−v_{d−1} при нечётном, оба равны 2d−3. В сумме получаем все W−3
    сдвига от нуля до W−4, достаточные при любом таком g.
    """
    h = (w - 1) // 2
    for group in range(h):
        labels = range(2 * group, n, w - 1)
        cycle = _cycle(w, group)
        for d in range(1, h + 1):
            shifts = (0,) if d == 1 else (0, 4 * d - 9) if d % 2 else (2 * d - 3, 2 * d - 4)
            for i, j in _factor(w, d - 1):
                for color, shift in enumerate(shifts):
                    for t, x in enumerate(labels):
                        y = labels[(t + shift) % len(labels)]
                        yield _arc(n, cycle[i], cycle[j], x + color, y + (color ^ (d % 2)))


def _cycle_reflections(n, w):
    """Диаметр два при L=W−3. Каждая группа пропускает отдельный цикл.

    На длине d≥2 отправляем номер x в s_d−x. Между слоями i и i+1
    через i+d и i−(d−1), 3≤d≤⌊W/2⌋, получаются смещения ±(s_d−s_{d−1}).
    При нечётном W выбираем приращения от 1 до ⌊W/2⌋−2, нуль даёт общий
    самый далёкий слой. При чётном W берём приращения от 0 до W/2−3.
    Получаем интервалы из W−4 и W−5 целых соответственно.
    """
    count = (w - 1) // 2
    for group in range(count):
        labels = range(group, n, count)
        cycle = _cycle(w, group)
        shift = 0
        for d in range(2, w // 2 + 1):
            if d > 2:
                shift += d - 3 + w % 2
            for i in range(w // 2 if 2 * d == w else w):
                j = (i + d) % w
                for t, x in enumerate(labels):
                    yield _arc(n, cycle[i], cycle[j], x, labels[(shift - t) % len(labels)])


def _complete(n, w, l):
    """При N(W−1−L)≤W−1 достаточно двух шагов.

    В обычной факторизации пропуски разных номеров не пересекаются. Если
    оба конца не имеют прямого выхода в другой слой, их номера совпадают,
    а L>W/2−1/2 гарантирует общий соседний слой вне двух исходных.
    """
    if l == w - 2 and w - 1 < n <= (w - 1) * (w - 2 - w % 2):
        return tuple(_cycle_shifts(n, w) if w % 2 else _paired_shifts(n, w))
    if l == w - 3 and n <= ((w - 1) // 2) * (w - 5 + w % 2):
        return tuple(_cycle_reflections(n, w))
    if w % 2 and l % 2 and n * (w - 1 - l) <= w - 1:
        return tuple(_odd_two(n, w, l))
    return tuple(_single(n, w, l, range(n)))


def _minimum(n, k, w, l):
    """Минимум вершин в каждой доле либо ноль вне области построения."""
    if not (3 <= k < n and 2 <= l <= w - 2) or n * k % 2 or n * w * l % 2:
        return 0
    if k == n - 1:
        return 1 if n * l >= w - 1 else 0
    minimum = (2 * (w - 1) + l - 1) // l
    return minimum if 2 * k >= n and 2 * minimum <= n else 0


# Тройки (x,y,d) задают все рёбра (i,x)—(i+d,y) по модулю W.
# Найдены переключениями концов рёбер на факторе по сдвигам слоёв.
# Это только начальные данные. На фактическом H проверяем всё покрытие.
_EXAMPLES = {
    (6, 4, 6, 4): (
        2,
        (
            (5, 1, 1),
            (2, 3, 2),
            (4, 0, 5),
            (3, 0, 1),
            (4, 0, 2),
            (2, 1, 1),
            (4, 5, 3),
            (5, 2, 2),
            (1, 5, 2),
            (4, 1, 2),
            (0, 3, 2),
            (2, 3, 3),
        ),
    ),
    (8, 5, 7, 5): (
        2,
        (
            (2, 7, 3),
            (4, 1, 5),
            (3, 3, 6),
            (0, 0, 2),
            (5, 2, 1),
            (5, 1, 3),
            (1, 3, 4),
            (5, 6, 6),
            (7, 2, 6),
            (2, 7, 2),
            (4, 0, 3),
            (1, 0, 6),
            (7, 5, 2),
            (4, 4, 6),
            (6, 3, 3),
            (1, 6, 5),
            (2, 0, 4),
            (6, 5, 3),
            (6, 4, 5),
            (3, 7, 4),
        ),
    ),
    (12, 5, 7, 2): (
        3,
        (
            (0, 4, 2),
            (4, 2, 2),
            (0, 6, 1),
            (1, 3, 4),
            (9, 2, 1),
            (7, 3, 6),
            (6, 10, 1),
            (8, 8, 3),
            (9, 11, 2),
            (5, 10, 3),
            (1, 7, 2),
            (11, 5, 3),
        ),
    ),
    (17, 4, 6, 3): (
        3,
        (
            (13, 1, 3),
            (7, 1, 2),
            (10, 9, 3),
            (16, 5, 3),
            (3, 7, 3),
            (12, 13, 5),
            (12, 6, 5),
            (15, 5, 1),
            (8, 6, 2),
            (3, 8, 2),
            (4, 14, 4),
            (15, 4, 5),
            (6, 9, 5),
            (11, 13, 4),
            (10, 14, 1),
            (5, 4, 1),
            (3, 7, 1),
            (15, 14, 2),
            (11, 12, 3),
            (8, 2, 1),
            (0, 0, 2),
            (2, 10, 4),
            (1, 16, 5),
            (9, 0, 5),
            (2, 11, 3),
            (16, 16, 3),
        ),
    ),
}

# Два более крупных примера кодируем заменами отдельных орбит
# в последовательности аффинных перестановок. Индексы от нуля.
_REPAIRS = {
    (49, 10, 4, 2): (
        ((25, 47, 1, 0),),
        (
            (0, 21, 0, 3),
            (5, 26, 25, 3),
            (13, 21, 13, 2),
            (21, 29, 33, 1),
            (22, 47, 22, 2),
            (26, 5, 11, 3),
            (33, 44, 33, 3),
            (44, 39, 20, 3),
            (46, 9, 46, 2),
        ),
    ),
    (58, 9, 6, 4): (
        ((13, 5, 3, 3), (57, 57, 3, 2)),
        (
            (5, 2, 12, 4),
            (20, 25, 20, 2),
            (22, 40, 22, 4),
            (25, 33, 40, 4),
            (37, 55, 22, 1),
            (48, 0, 49, 3),
            (55, 37, 24, 5),
            (58, 48, 57, 3),
            (61, 3, 54, 5),
            (75, 1, 17, 4),
            (113, 5, 55, 4),
        ),
    ),
}


def _affine(n, w, l, forms):
    """Перестановка x→ax+b со сдвигом слоя 1+(ux+v) mod (W−1).

    У каждого номера есть по одному исходящему и входящему ребру.
    Для нечётного L последнюю единицу степени дают пары соседних
    членов перестановки, а для нечётного N — антиподы на слоях.
    """
    for index, (a, b, u, v) in enumerate(forms):
        if index < l // 2:
            for x in range(n):
                yield x, (a * x + b) % n, 1 + (u * x + v) % (w - 1)
        elif n % 2:
            for x in range(n):
                yield x, x, w // 2
        else:
            for x in range(n // 2):
                yield (2 * a * x + b) % n, (2 * a * x + b + a) % n, 1 + (u * x + v) % (w - 1)


def _orbits(n, k, w, l, adj, four):
    """Ограниченный набор схем независимо от числа помеченных графов."""
    key = n, k, w, l
    if key in _EXAMPLES:
        yield _EXAMPLES[key]
    if key == (8, 6, 7, 5):
        # В дополнении примера (8,5) есть паросочетание (05)(31)(72)(46).
        # Сопоставляем его дополнению заданного H. Добавленные внутренние
        # рёбра не увеличат расстояний.
        missing = [(x, y) for x, y in combinations(range(n), 2) if y not in adj[x]]
        pi = dict(zip((0, 5, 3, 1, 7, 2, 4, 6), (v for edge in missing for v in edge), strict=True))
        yield 2, tuple((pi[x], pi[y], d) for x, y, d in _EXAMPLES[8, 5, 7, 5][1])
    if key in _REPAIRS:
        forms, changes = _REPAIRS[key]
        arcs = list(_affine(n, w, l, forms))
        for i, x, y, d in changes:
            arcs[i] = x, y, d
        yield 3, arcs
    # При недостижимости трёх шагов берём два дальних сдвига.
    # На крупных основаниях ограничиваем число полных проверок двумя.
    if four:
        starts = ((1, 4, 1, 3), (1, 13, 3, 6))
    else:
        starts = ((1, 2, 4, 1), (-3, 2, 2, 1), (5, 4, 4, 3), (-1, 5, 2, 0))
    for first in starts[: 2 if n > 24 else 4]:
        if gcd(n, first[0]) == 1:
            forms = (first, (1, 3, 2, 1), (1, 5, 1, 1))
            yield 3, _affine(n, w, l, forms[: (l + 1) // 2])


def _radius(n, w, adj, local, ports, limit):
    """Битовые шары всех представителей орбит, по одному из каждого номера.

    Сдвиг слоя — автоморфизм. Шар радиуса r+1 вершины (0,x) равен
    объединению шаров радиуса r её замкнутой окрестности. В каждом слое
    эти шары получаются циклическим сдвигом масок первого слоя на iN бит.
    Поэтому достаточно N источников даже для произвольного основания H.
    """
    size = n * w
    full = (1 << size) - 1
    balls = [mask | sum(1 << y for y in row) for mask, row in zip(local, ports, strict=True)]
    if limit == 3:
        # dist(0,y) ≤ 3 тогда и только тогда, когда B₂(0) пересекает B₁(y).
        # Сначала пробуем опровергнуть это для одной исходной вершины.
        two = reduce(or_, map(balls.__getitem__, adj[0]))
        for y in ports[0]:
            shift, x = divmod(y, n)
            d = shift * n
            two |= (balls[x] << d) & full | (balls[x] >> (size - d))
        for d in range(n, size, n):
            # Поворачиваем B₂ назад вместо поворота каждого B₁ вперёд.
            rolled = (two >> d) | (two << (size - d))
            for mask in balls:
                if not rolled & mask:
                    return None
    rows = [row + ext for row, ext in zip(adj, ports, strict=True)]
    for distance in range(2, limit + 1):
        lookup = [(x << h) & full | (x >> (size - h)) for h in range(0, size, n) for x in balls]
        values = (reduce(or_, map(lookup.__getitem__, row)) for row in rows)
        if distance == limit:
            return distance if all(mask == full for mask in values) else None
        balls = list(values)
        if all(mask == full for mask in balls):
            return distance
    return None


def _expand(n, w, ports):
    """Каждая неориентированная пара выдаётся один раз, из меньшего слоя."""
    return tuple(
        (i * n + x, i * n + y)
        for i in range(w)
        for x, row in enumerate(ports)
        for y in row
        if i * n + y < n * w
    )


def _four_allowed(n, k, w, l):
    """Диаметр прежнего нулевого старта при чётном L не меньше четырёх.

    В construct_external сдвигается номер i+Wx на ±1,…,±L/2. До слоя
    b=⌊W/2⌋ из нулевого надо не менее двух переходов, а при b>L — трёх.
    За три перехода из номера x получаются лишь номера x и x−1, поскольку
    суммарный сдвиг равен b или b−W. Если один из трёх шагов внутренний,
    дополнительно возможны соседи x, соседи x со сдвигом −1 или соседи x−1.
    В самом деле, при двух переходах через слой с номером больше b первый
    переход уменьшает номер, а второй обхода через нуль уже не делает.
    Поэтому максимум 3K+2 цели. Это оценка конкретного старта, не задачи Q.
    """
    return l % 2 == 0 and (w // 2 > l or n > 3 * k + 2)


@lru_cache(maxsize=128)
def _cyclic(n, k, w, l, h, joint):
    """Проверяет все орбиты, включая петли фактора с антиподным сдвигом."""
    from . import rules

    four = rules.segment_bound(n, k, w, l, n, 3) < n * (w - 1)
    # В совместном старте меняем основание ради четырёх шагов только
    # при доказанном запрете трёх. Иначе четвёртый шар строить незачем.
    allow_four = _four_allowed(n, k, w, l) and (
        not joint or rules.bound(n, k, w, l, rules.bound(n, k)[0])[0] >= 4
    )
    if four and not allow_four:
        return None, 4
    adj = [[x, (x + 1) % n, (x - 1) % n] for x in range(n)]
    for x, y in h:
        adj[x].append(y)
        adj[y].append(x)
    local = [sum(1 << y for y in row) for row in adj]
    fallback = None
    for goal, arcs in _orbits(n, k, w, l, adj, four):
        ports = [[] for _ in range(n)]
        for x, y, d in arcs:
            ports[x].append(y + n * d)
            if x != y or 2 * d != w:
                ports[y].append(x + n * (w - d))
        if any(len(row) != l or len(set(row)) != l for row in ports):
            continue
        limit = 4 if fallback is None and allow_four else goal
        d = _radius(n, w, adj, local, ports, limit)
        if d is not None:
            if d <= 3 or four:
                return _expand(n, w, ports), d
            fallback = ports
    return _expand(n, w, fallback) if fallback is not None else None, 4


def _small(n, k, w, l):
    """Ограничение затрат пробного построения. Не является теоремой о границе."""
    from . import voltage

    return (
        3 <= k < n - 1
        and 2 <= l <= min(6, w - 2)
        and w <= 12
        and n <= 64
        and not n * k % 2
        and not n * w * l % 2
        # У сохранённого подъёма уже есть согласованное основание диаметра два.
        and not voltage.applies(n, k, w, l)
    )


@lru_cache(maxsize=128)
def _base(n, k):
    """Для совместного старта берём только доказанно оптимальное основание."""
    from . import _native, rules

    h = _native.search(n, k, 1, 0, (), (), 0, 2, 0, 0, b"", {})
    if h["diameter"] == rules.bound(n, k)[0]:
        return tuple(_native.canon(n, 1, h["chords"]))
    return None


def candidate(n, k, w, l):
    """Выбирает оптимальное основание и переходы либо возвращает None."""
    minimum = _minimum(n, k, w, l)
    if minimum and k == n - 1:
        h = tuple((i, j) for i, j in combinations(range(n), 2) if 1 < j - i < n - 1)
        return h, _complete(n, w, l)
    if minimum and (n, k, w, l) not in ((8, 5, 7, 5), (8, 6, 7, 5)):
        h, left, right = unequal_groups.bipartite(n, k)
        if min(len(left), len(right)) >= minimum:
            return h, tuple(_two_colors(n, w, l, left, right))
    if _small(n, k, w, l) and (h := _base(n, k)):
        edges, _ = _cyclic(n, k, w, l, h, True)
        if edges:
            return h, edges
    return None


def construct(n, k, w, l, h):
    """Строит переходы на фиксированном проверенном основании H."""
    minimum = _minimum(n, k, w, l)
    if minimum and k == n - 1:
        return _complete(n, w, l)
    if minimum and (n, k, w, l) not in ((8, 5, 7, 5), (8, 6, 7, 5)):
        parts = unequal_groups.split(n, k, h, minimum)
        if parts:
            return tuple(_two_colors(n, w, l, *parts))
    if _small(n, k, w, l):
        return _cyclic(n, k, w, l, tuple((x, y) for x, y in h), False)[0]
    return None
