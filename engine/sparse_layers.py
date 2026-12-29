"""Переходы степени 2≤L<W−1 с диаметром не больше трёх.

В полном основании достаточно одного ребра на пару слоёв. Если основание
содержит остовный K_{a,b}, достаточно четырёх рёбер с разными парами
цветов. Выбираем их концы противоположных цветов по отношению к целям
и тратим не более одного внутреннего шага в каждом слое.

На W слоях используем разбиение полного графа на паросочетания при чётном
W или на циклические 2-факторы при нечётном. Конструкция переходов линейна
по размеру ответа. Отсутствие конструкции не исключает других решений.
"""

from itertools import combinations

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


def candidate(n, k, w, l):
    """Выбирает оптимальное основание и переходы либо возвращает None."""
    minimum = _minimum(n, k, w, l)
    if not minimum:
        return None
    if k == n - 1:
        h = tuple((i, j) for i, j in combinations(range(n), 2) if 1 < j - i < n - 1)
        return h, _complete(n, w, l)
    h, left, right = unequal_groups.bipartite(n, k)
    if min(len(left), len(right)) < minimum:
        return None
    return h, tuple(_two_colors(n, w, l, left, right))


def construct(n, k, w, l, h):
    """Строит переходы на фиксированном проверенном основании H."""
    minimum = _minimum(n, k, w, l)
    if not minimum:
        return None
    if k == n - 1:
        return _complete(n, w, l)
    parts = unequal_groups.split(n, k, h, minimum)
    return tuple(_two_colors(n, w, l, *parts)) if parts else None
