"""Чётное число копий каркаса при W≥5, L=W−1, N=2K+W−1.

Параметры, подстановки поля и межслойные переходы взяты из tight_layers.
Здесь число t копий кратно 4. У каждой копии две части по s вершин.
В аффинном случае s=W и две части одной копии в слое связаны
тождественным паросочетанием. В проективном s=W−2 и этой связи нет.
Переход между слоями меняет знак, сохраняет номер копии и действует
сдвигом группы порядка s, одинаковым для всех копий одного знака.

Пусть t=2h. На копиях ориентируем вперёд шаги 1,…,h−1 и по возрастанию
шаг h. Каждая дуга u→v даёт полное соединение плюса u с минусом v.
Степени выхода в двух половинах номеров равны h и h−1. Для одинаковых
знаков зададим A_uv допустимых разностей из плюса u в плюс v, в минусе
разрешим ровно дополнительные разности (без нуля при u=v). Нужные суммы
строк A равны (h−1)s+(s−1)/2 и hs+(s−1)/2. Это делает степень в обоих
знаках равной K. Диагонали чётны и симметричны по обращению разности.

Диаметр между слоями. Для разных знаков прямое ребро или одно из двух
внутренних исправлений покрывает каждую разность по дополнительности.
Для одинаковых знаков при разных номерах копий хватает дуги между ними
и одного перехода между слоями. При совпавших номерах действуют разности
строк и столбцов таблицы поля из tight_layers, покрывающие всю группу.

В одном слое для разных знаков укладываемся в два шага через исходящую
дугу плюса или входящую дугу минуса, поскольку 0<A_uv<s для u≠v.
При одинаковых знаках в одной копии есть общий сосед в другой копии.
В аффинном случае для одинаковых знаков двух разных копий достаточно
дуги и внутреннего тождественного паросочетания.

В проективном случае s=4a+3, b=(s−1)/2 нечётно. Назовём блок большим,
если в нём ≥b+1 соседей. Любые два плюса из первых h копий имеют общий
минус в копии h, а минусы из последних h копий имеют общий плюс в h−1.
Для остальных пар плюсов ищем общий большой блок справа, а для минусов
слева. Из двух степеней ≥b+1 следует пересечение по принципу Дирихле.

При h≥4 справа у левого плюса h/2+1 больших блоков, у правого ≥h/2+1.
Действительно, значения c на h−1 цветах левой половины максимально
равномерны с суммой (h−2)s/2. Если их максимум ≤b, то все правые
внедиагональные блоки велики. Иначе значения b,b+1 и число b равно
(h−1+s)/2. Для минусов слева получается ещё один большой блок на
диагонали, т.е. у левого минуса ≥h/2+2, у правого h/2−1. Нужные суммы
чисел блоков больше h. При h=2 внутренние ряды содержат два больших
блока, поперечные один. Этого также достаточно.

Для h≥4 сумма (h/2−1)s лежит между h−1 и (h−1)(s−1), поэтому
равномерное деление на h−1 цветов даёт только 1,…,s−1. В поперечных
блоках делим hs/2 с поправкой не более единицы на h, результат тоже
строго между 0 и s. При h=2 это видно из формул непосредственно.
В полном двудольном блоке (+i,−(i+1)) берём чередующийся путь с
заданными концами. Переходы между путями идут попарно по плюсам
(разность 0) или по минусам (разность A_uv, первая в дополнении).
Каждый конец задаётся один раз, включая замыкание цикла.
"""

from itertools import combinations


def _counts(s, t):
    """Симметричная таблица степеней. Номера 0,…,h−1 соответствуют большему выходу."""
    h = t // 2
    a = [[0] * t for _ in range(t)]
    base = (s - 1) // 2
    diag = base - base % 2
    if h == 2:
        # Единственное внутреннее паросочетание должно иметь обе окраски.
        diag = (base - 1) // 2 * 2
        total = 1
    else:
        total = (h // 2 - 1) * s
    cross = (h - 1) * s + base - diag - total
    normal, extra = divmod(total, h - 1)
    ordinary, bonus = divmod(cross, h)
    for i in range(h):
        a[i][i] = diag
        a[h + i][h + i] = diag + (2 if h == 2 else 0)
        for j in range(i + 1, h):
            # Цвета рёбер K_h при h чётном. В каждой строке h−1 разных цветов.
            color = (2 * i if j == h - 1 else i + j) % (h - 1)
            c = normal + (color < extra)
            a[i][j] = a[j][i] = c
            a[h + i][h + j] = a[h + j][h + i] = s - c
        for j in range(h):
            a[i][h + j] = a[h + j][i] = ordinary + ((j - i) % h < bonus)
    return a


def _forward(i, j, t):
    d = (j - i) % t
    return 0 < d < t // 2 or (d == t // 2 and i < j)


def _order(s, t, counts):
    """Чередуем направления прохода в полных блоках (+u,−(u+1))."""
    size = s * t
    # Для стыка блоков выбираем одно ребро между их одноимёнными частями.
    minus = [0] * t
    for i in range(0, t, 2):
        a, b = i + 1, (i + 2) % t
        # Разность, равная размеру начального отрезка, входит в дополнение.
        minus[max(a, b)] = counts[a][b]
    result = []
    for i in range(t):
        j = (i + 1) % t
        block = []
        for x in range(s):
            block.extend((s * i + x, size + s * j + (minus[j] + x + 1) % s))
        result.extend(block[::-1] if i % 2 else block)
    return result


def _parameters(n, w):
    from .tight_layers import _prime_power

    if n % (2 * w) == 0 and n >= 6 * w and (field := _prime_power(w)):
        return w, field
    s = w - 2
    if n % (2 * s) == 0 and n >= 8 * s and (w - 1) & (w - 2) == 0:
        return s, None
    return None


def applies(n, k, w, l):
    """Область дополнительной конструкции за границей равенства."""
    if w < 5 or w % 2 == 0 or n <= 0 or n % 8 not in (0, 2, 6) or not w - 1 <= l <= n * (w - 1):
        return False
    if not n - w + 1 + 2 * (n % 8 == 6) <= 2 * k < n - 2:
        return False
    return _parameters(n, w) is not None


def candidate(n, k, w):
    if n % 8 or n != 2 * k + w - 1:
        return None
    return expanded(n, k, w, w - 1)


def _odd(s, t, affine, diff):
    """Продолжение двух нечётных построений tight_layers по обеим степеням.

    Пусть M=st нечётно. В группе порядка M объединяем ненулевые
    разности в обратные пары. Первые ⌈(M−1)/4⌉ пар используем в плюсе,
    последние столько же в минусе. При M≡3 mod 4 одна пара общая,
    что стоит единицы степени сверх K₀. При этом покрытие всех разностей
    сохраняется. Полные блоки идут из +i в −(i+d), d=1,…,h=⌊t/2⌋.
    Для разных знаков внутри слоя достаточно блока d=1 с исправлением
    в одном из знаков. В аффинном случае по-прежнему есть паросочетание
    при d=0. Цикл переходит из плюса в одноимённый минус, затем в плюс
    предыдущей копии. Метка меняется после каждого полного оборота.

    В проективном случае t≥5. Для одинаковых знаков разности двух
    полных блоков дают все смещения копий кроме ±h. Их в плюсе даём
    непосредственно, в минусе двумя шагами ±h/2 (деление по модулю t).
    Наборы сдвигов не пересекаются и содержат по 2s элементов, не более
    ⌊(M−1)/4⌋ обратных пар каждый. Для цикла идём из плюса смещением
    2 в минус и возвращаемся в следующий по порядку плюс (шаг −1
    или −2 по копиям). Проверка путей между слоями та же, что выше.
    """
    size, half = s * t, t // 2
    rank = [0] * size
    indices = range(1, size)
    if affine:
        order = [sign + s * (-i % t) + i // t for i in range(size) for sign in (0, size)]
    else:
        reserved = half * pow(2, -1, t) % t

        def priority(u):
            step = min(u // s, t - u // s)
            return -1 if step == half else int(step == min(reserved, t - reserved))

        indices = sorted(indices, key=priority)
        order = [v for i in range(size) for v in (i, size + (i + 2 * s) % size)]
    index = 0
    for u in indices:
        if not rank[u]:
            i, x = divmod(u, s)
            index += 2
            rank[u] = rank[(-i % t) * s + diff[x][0]] = index
    return order, rank


def expanded(n, k, w, l):
    """Расширение базовой конструкции по обеим степеням без изменения цикла.

    Внутри копии соединяем +x с −(x+d) для 1≤d≤K−K₀<s. Эти пары
    свободны в обоих вариантах конструкции. Снаружи для каждой пары
    слоёв исходное паросочетание состоит из двух биекций разных знаков.
    Добавляем до N/2−1 циклических сдвигов каждой биекции и до N/2
    сдвигов между одинаковыми знаками. Распределяем полные паросочетания
    по циклическим расстояниям слоёв 1,…,(W−1)/2. Каждое даёт степень
    два на всех слоях. Для нечётного остатка на расстоянии один оставляем
    последний сдвиг разных знаков только от плюса к минусу по направлению
    цикла. Все вершины получают ещё по одному ребру.
    """
    from .tight_layers import _field

    if not applies(n, k, w, l):
        return None
    size = n // 2
    extra = k - (n - w + 1) // 2 - (n % 8 == 6)
    s, affine = _parameters(n, w)
    if affine:
        add, mul = _field(w, *affine)
        neg = [row.index(0) for row in add]
        diff = [[add[y][neg[x]] for y in range(s)] for x in range(s)]
    else:
        _, mul = _field(w - 1, 2, (w - 1).bit_length() - 1)
        inv = [0] + [row.index(1) for row in mul[1:]]
        diff = [[mul[y + 1][inv[x + 1]] - 1 for y in range(s)] for x in range(s)]
    t = size // s
    if t % 2:
        order, rank = _odd(s, t, affine, diff)
    else:
        counts = _counts(s, t)
        order = _order(s, t, counts)
        # Обратные пары ненулевых разностей подряд.
        rank = [0] * s
        index = 0
        for i in range(1, s):
            if not rank[i]:
                index += 2
                rank[i] = rank[diff[i][0]] = index

    def adjacent(u, v):
        if u > v:
            u, v = v, u
        i, x = divmod(u % size, s)
        j, y = divmod(v % size, s)
        if u < size <= v:
            arc = 1 <= (j - i) % t <= t // 2 if t % 2 else _forward(i, j, t)
            return arc or (i == j and (bool(affine) or x != y) and (y - x) % s <= extra)
        d = diff[x][y]
        if t % 2:
            value = rank[(j - i) % t * s + d]
            return value <= (size + 1) // 2 if u < size else value > (size - 1) // 2 - (size % 4 == 3)
        positive = rank[d] <= counts[i][i] if i == j else d < counts[i][j]
        return positive == (u < size)

    chords = tuple(
        (i, j) for i, j in combinations(range(n), 2) if 1 < j - i < n - 1 and adjacent(order[i], order[j])
    )
    pos = [0] * n
    for idx, vertex in enumerate(order):
        pos[vertex] = idx
    edges = []
    pairs, single = divmod(l - w + 1, 2)
    whole, residual = divmod(pairs, (w - 1) // 2)
    for i, j in combinations(range(w), 2):
        if affine:
            a = add[mul[i][j]][neg[mul[j][j]]]
            b = add[mul[i][j]][neg[mul[i][i]]]
            first, second = add[a], add[b]
        else:
            c = 1 if j == w - 1 else i ^ j
            first = second = [mul[c][x + 1] - 1 for x in range(s)]
        distance = min(j - i, w - j + i)
        # Остаток отдаём наибольшим расстояниям, чтобы при нечётной
        # добавке на расстоянии один всегда была свободна половина пары.
        count = whole + (distance > (w - 1) // 2 - residual)
        other = max(0, count - size)
        half = single and distance == 1
        for u in range(size):
            base = u - u % s
            x, y = base + first[u % s], base + second[u % s]
            edges.append((i * n + pos[u], j * n + pos[size + x]))
            edges.append((i * n + pos[size + y], j * n + pos[u]))
            if not count and not half:
                continue
            for d in range(min(count, size)):
                v = (u + d) % size
                edges.append((i * n + pos[u], j * n + pos[v]))
                edges.append((i * n + pos[size + u], j * n + pos[size + v]))
            for d in range(1, other + 1 + (half and j == i + 1)):
                edges.append((i * n + pos[u], j * n + pos[size + (x + d) % size]))
            for d in range(1, other + 1 + (half and j == w - 1 and i == 0)):
                edges.append((i * n + pos[size + (y + d) % size], j * n + pos[u]))
    return chords, tuple(sorted(edges))
