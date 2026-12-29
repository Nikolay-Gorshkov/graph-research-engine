"""Явные построения для W≥4, L=1 и диаметра три.

Две доли. Если дополнение распадается на компоненты, которые можно
разделить на две совокупности по ≥2(W−1) вершин, между ними в основании
есть все рёбра. Для каждой пары слоёв выделяем четыре перехода всех
цветовых типов. Для любых двух целей выбираем переход с противоположными
цветами концов. Получаем путь с одним внутренним шагом в каждом слое.

Разностное покрытие. В каждой из m=W−1 групп есть вершины с метками
0,...,s−1. В первых N mod m группах дублируем метку номера группы
по модулю s. Между разными группами соединяем x,y при x+y ∈ A по модулю s,
где A−A = Z_s. Для любых x,y есть z с x+z,y+z ∈ A. В третьей группе
вершина z служит общим соседом, что даёт диаметр основания два.
Между каждой парой слоёв сопоставляем целые группы одинакового размера
и одинаковые исходные метки. Для этого на слоях назначаем циркулянт
степени r=N mod m, причём Wr чётно вследствие чётности NW и Wm.
Рёбрам циркулянта соответствуют группы с копией, прочим обычные.
Если ни одна из двух целей не в выделенной группе,
используем переход с меткой z. Иначе переходим от самой цели, затем
достаточно двух шагов в другом слое. При L=1 для диаметра два вне слоя
достижимо не более 2K+1 < N(W−1) вершин. Оба диаметра минимальны при
K<N−1 независимо от добавленных рёбер.

При N=ms и K≥(m−1)|A| достройка гарантирована. Достаточно |A|=O(√s),
например, по линейкам Вихмана (doi:10.1112/jlms/s1-38.1.465). Перебор
в _cover проверяет каждое покрытие независимо. При r>0 достройка
эвристическая, используются только положительные сертификаты.
"""

from functools import lru_cache
from itertools import chain, combinations, product
from math import gcd, isqrt

from . import layer_blocks, layer_coloring, layer_geometry, three_dense
from .codec import pairs
from .verify import rebuild


def impossible(n, k, w):
    """Запрещает диаметр ≤3 при L=1 для любого основания.

    Пусть X_AB есть группа слоя A с партнёрами в B. Все группы непусты.
    Иначе из x в A до B остаются лишь пути внешний–внутренний–внешний,
    достигающие не более K целей. Для x в X_AC и y в X_BD при четырёх
    разных слоях возможен только путь внутренний–внешний–внутренний
    через переход AB. Следовательно, у каждой вершины есть сосед в каждой
    чужой группе её слоя. При K<N−1 это означает s=min |X_AB|≥2.

    Минимум r числа соседей в чужой группе удовлетворяет
    r(K−r)≥(W−3)s. В самом деле, пусть x в X_AC имеет r соседей в X_AB.
    Каждый их партнёр в X_BA расходует ≥r рёбер на X_BC, остаётся ≤K−r
    для покрытия всех X_BD, D вне A,B,C. В расчёте берём меньшую целую
    оценку для r. Кроме этих путей покрыть X_BC могут партнёры соседей
    внешнего партнёра x в слое C. Их не более F=K−(W−3)r, поскольку
    в C партнёру нужны соседи и в остальных W−3 чужих группах.

    Итак, до N−s_i целей вне X_BA, где s_i=|X_AB|, требуется ≥b_i
    соседей в X_AB, K·b_i≥N−s_i−F с округлением вверх. В каждом слое
    суммируем ограничения Σ_{i≠j}b_i≤K по всем m=W−1 группам j.

    Для минимального AB необходимо покрыть все пары X_AC × X_BD, C≠D.
    Их число не менее (t−1)s(2N−Ws), где t=W−2. Действительно, из
    (N−s)² вычитается скалярное произведение двух векторов размеров,
    максимальное при концентрации всего избытка e=N−ms в одной общей
    координате. Через один переход достижимо не более (K−r)²+(t−1)r²
    таких пар. После дополнения обоих векторов степеней до суммы K
    их скалярное произведение не меньше tr²+2r(K−tr).
    """
    if w < 4 or k >= n - 1:
        return False
    m, t = w - 1, w - 2
    # Сумма двух ограничений после исключения s. Правая часть
    # возрастает до K/t включительно, см. square_impossible.
    b = k // t
    if 2 * (t - 1) * n > k * k + t * k * b - 2 * b * b:
        return True
    for s in range(2, n // m + 1):
        disc = k * k - 4 * (t - 1) * s
        if disc < 0:
            break
        r = (k - isqrt(disc) + 1) // 2
        f = k - (t - 1) * r
        if t * r > k or t * ((t * n - m * f + k - 1) // k) > m * k:
            break
        h = k - r
        if (t - 1) * (2 * n - w * s) > h * h + (t - 1) * r * r:
            continue
        b = max(r, (n - s - f + k - 1) // k)
        if (n - s) * b > k * s:
            continue
        # У x в X_AC должно быть также ≥ceil((N−s−|X_BC|)/h) соседей
        # в X_AB. В сумме по t вариантам C минимум достигается покупкой
        # первых снижений с цены c за d вершин каждое, затем за h.
        # Не менее s вершин каждого X_AC платят эту цену, остальные e
        # требуют хотя бы b соседей. Все рёбра вместе занимают ≤Ks концов.
        e = n - m * s
        c = (n - 2 * s + h - 1) // h
        d = n - 2 * s - (c - 1) * h
        g = t * c - min(t, e // d) - max(0, e - t * d) // h
        if s * g + e * b <= k * s:
            return False
    return True


def square_impossible(n, k, w):
    """Запрещает диаметр три при L=1 и доказанном диаметре основания два.

    Пусть t=W−2, m=t+1, N=mr², K=tr. При диаметре ≤3 обозначим через b
    истинный минимум числа соседей в чужой группе и через s наименьший
    размер группы. Как в impossible, имеем
        (t−1)s ≤ b(K−b),
        (t−1)(2N−Ws) ≤ (K−b)²+(t−1)b².
    Умножая первое на W и складывая, получим
        2(t−1)N ≤ K²+tKb−2b².
    Правая часть строго возрастает на [0,K/t] при t≥2 и при b=K/t
    достигает ровно левой. Значит b=r, s=r², все группы равны, в своей
    группе рёбер нет, в каждой чужой ровно r соседей у каждой вершины.

    Фиксируем A,B. Переходы отождествляют X_AB с X_BA, получаем множество
    Ω из r² точек. Для каждого C вне A,B выпишем r² строк U_C, по одной
    на вершину X_AC, со списком её r соседей в Ω. Аналогично V_C со
    стороны B. Каждая точка входит в r строк каждого списка. При C≠D любая
    строка U_C пересекает любую V_D, поскольку возможен лишь путь через
    переход AB. Пересечение единично, поскольку сумма размеров по V_D
    равна r². Каждая пара точек лежит в одной или более строках U и V
    по диаметру основания два. Поэтому все эти строки имеют общий индекс C.

    Для строки X из U_C рассмотрим t_Y=|X∩Y| по Y из V_C. Нулевых
    пересечений не более r, так как до таких целей возможен лишь путь
    через C, где за один внутренний шаг из X_CA в X_CB есть r вариантов.
    Значит Σ(t_Y−1)₊≤r, поскольку Σt_Y=r². Тогда
        Σ binom(t_Y,2) ≤ binom(r,2)+1.
    Максимум при концентрации избытка r в частях r−1 и 1 по выпуклости.
    Так что пары из X имеют в V не более одного повтора в сумме. При
    равенстве с X совпадает одна из строк V (здесь важно r≥3).

    Для кратностей α_p, β_p каждой пары в U,V имеем
        tr² binom(r,2)−binom(r²,2) = Σ(β_p−1) ≤ Σα_p(β_p−1) ≤ tr².
    Отсюда (r−1)((t−1)r−1)≤2t. При t≥2, r≥3 остаётся лишь t=2, r=3
    и равенство во всём. Значит каждая строка U совпадает со строкой V.
    Дубликаты строк U невозможны, так как для соответствующей строки V
    это дало бы ≥3 повторов пар в U, вопреки симметричной оценке.
    Поэтому списки совпадают с точностью до порядка. Но тогда α_p=β_p
    и для какой-то пары β_p>1, что исключает равенство в первой оценке.
    """
    if w < 4:
        return False
    r, rest = divmod(k, w - 2)
    return not rest and r >= 3 and n == (w - 1) * r * r


def _prime(r):
    return r >= 2 and all(r % a for a in range(2, isqrt(r) + 1))


def _field(r):
    """Таблицы сложения и умножения для простых порядков и F₉."""
    if r == 9:
        # Номер a+3b представляет a+bi, где i²=−1. У X²+1 нет корней в F₃.
        add = [[0] * r for _ in range(r)]
        mul = [[0] * r for _ in range(r)]
        for x, y in product(range(r), repeat=2):
            b, a = divmod(x, 3)
            d, c = divmod(y, 3)
            add[x][y] = (a + c) % 3 + 3 * ((b + d) % 3)
            mul[x][y] = (a * c - b * d) % 3 + 3 * ((a * d + b * c) % 3)
        return add, mul
    if not _prime(r):
        return None
    return (
        [[(x + y) % r for y in range(r)] for x in range(r)],
        [[x * y % r for y in range(r)] for x in range(r)],
    )


def nonoptimal_candidate(n, k, w):
    """Контрпример с D(H)=D=3. Для Q это основание недопустимо.

    Пусть r≥3 есть степень нечётного простого, m=(r+3)/2. При NW≤4096
    единственный составной порядок поля в этом семействе равен 9.
    В каждой группе F_r² выбираем
    (r+1)/2 различных линейных форм с точностью до множителя. Действие
    J=[[1,1],[d−1,−1]] на формах справа при квадратичном невычете d
    разбивает r+1 направлений на пары. Действительно, J²=dI, а собственное
    значение давало бы квадратный корень из d. Берём по представителю от
    пары, в том числе обе координатные формы, лежащие в разных парах.

    Две точки разных групп соединены при равенстве двух линейных форм.
    У группы i выбираем x по направлению к предшественнику, y к преемнику,
    прочие формы распределяем по оставшимся группам. У вершины ровно r
    соседей в каждой чужой группе. Две вершины разных групп имеют общего
    соседа в группе, соседней с первой по циклу и отличной от второй.
    Там формы к исходным группам независимы. В одной группе некоторые
    пары не совпадают ни по одной форме, до них нужно три шага.

    Между парой слоёв сопоставляем выделенные группы по J на столбцах.
    Для целей вне этих групп путь через переход задают две линейные
    формы на его исходной точке, одна выбранная и одна из дополнения.
    Они независимы. Если ровно одна цель в выделенной группе, переходим
    от неё, затем достаточно двух шагов в другом слое между группами.
    Если обе цели в выделенных группах, переводим их в одну нумерацию.
    Ненулевая разность аннулируется одной из r+1 форм. До перехода либо
    после него можно пройти через общего соседа. Для одинаковых точек
    достаточно самого перехода. Нижняя оценка три следует из L=1.
    """
    if not square_impossible(n, k, w):
        return None
    m, r = w - 1, k // (w - 2)
    if 2 * m != r + 3 or (field := _field(r)) is None:
        return None
    add, mul = field
    neg = [row.index(0) for row in add]
    squares = {mul[x][x] for x in range(r)}
    nonsquare = next(u for u in range(2, r) if u not in squares)
    coeff = add[nonsquare][neg[1]]
    seen = set()
    slopes = []
    for z in [0, r, *range(1, r)]:
        if z in seen:
            continue
        a, b = (0, 1) if z == r else (1, z)
        p, q = add[a][mul[coeff][b]], add[a][neg[b]]
        seen.add(mul[p].index(q) if p else r)
        slopes.append(z)
    size = r * r
    adj = [set() for _ in range(n)]

    def fibers(i, j):
        diff = (j - i) % m
        rows = [[] for _ in range(r)]
        for x, y in product(range(r), repeat=2):
            if diff == 1:
                z = y
            elif diff == m - 1:
                z = x
            else:
                z = add[x][mul[slopes[diff]][y]]
            rows[z].append(i * size + x * r + y)
        return rows

    for i, j in combinations(range(m), 2):
        for a, b in zip(fibers(i, j), fibers(j, i)):
            for u, v in product(a, b):
                adj[u].add(v)
                adj[v].add(u)
    # Каждый оборот проходит группы по порядку, y текущей точки равен
    # x следующей. При фиксированном b замена a на первую координату
    # следующего оборота d — биекция. В последней паре (c,d) при
    # фиксированном d замена b на c=d+b также биекция. В d берём
    # следующий номер лексикографически, в c складываем элементы поля.
    order = []
    for a, b in product(range(r), repeat=2):
        d = (a + (b == r - 1)) % r
        c = add[d][b]
        row = [(a, b), (b, a)] * (m // 2 - 1)
        row.extend([(a, b), (b, c), (c, d)] if m % 2 else [(a, b), (b, d)])
        order.extend(i * size + x * r + y for i, (x, y) in enumerate(row))
    groups = [range(i * size, (i + 1) * size) for i in range(m)]
    perm = [
        i * size + add[x][y] * r + add[mul[coeff][x]][neg[y]]
        for i, x, y in product(range(m), range(r), range(r))
    ]
    return _result(n, w, order, adj, groups, perm)


def _parabola(m, r):
    """Достигает диаметра два при m≥4 и нечётном простом r.

    Группы F_r². Внутри группы ставим клики по первой координате.
    Обычно две группы соединяем по y+y'=(x−x')². Исключения по шагу
    ⌊m/2⌋ соединяем тождественным паросочетанием при чётном m, а при
    нечётном добавляем ещё (r−1)/2 паросочетаний. Получаем степень
    (m−1)r. Между обычными группами хватит одного шага внутри клики
    и одного по параболе. Для исключительной пары групп есть третья
    с двумя обычными связями (при нечётном m исключения образуют цикл).
    При x≠x' общий сосед в ней находится вычитанием двух уравнений,
    поскольку 2(x−x') обратимо. Так же обрабатываем одну группу. При
    x=x' достаточно клики и тождественного паросочетания.

    В гамильтоновом цикле перебираем клики по (x,i), i есть номер группы.
    Внутри клики идём шагом −1, выходим при y на единицу больше входного.
    После m клик с фиксированным x новое y равно −y при нечётном m,
    y+1 при чётном. Поэтому старт с y=0 замыкается через r оборотов.
    Каждая группа доминирует, значит до нужного перехода ≤1 шага, после
    него ≤2. Вместе с square_impossible получаем точное значение четыре.
    """
    size = r * r
    n = m * size
    adj = [set() for _ in range(n)]

    def edge(u, v):
        adj[u].add(v)
        adj[v].add(u)

    order = []
    y = 0
    for x, i in product(range(r), range(m)):
        base = i * size + x * r
        order.extend(base + (y - j) % r for j in range(r))
        y = ((i == m - 1) - y - 1) % r
        for u, v in combinations(range(base, base + r), 2):
            edge(u, v)
    for i, j in combinations(range(m), 2):
        if min(j - i, m - j + i) == m // 2:
            count = (r + 1) // 2 if m % 2 else 1
            for x, y, d in product(range(r), range(r), range(count)):
                edge(i * size + x * r + y, j * size + x * r + (y + d) % r)
        else:
            for x, y, z in product(range(r), repeat=3):
                edge(i * size + x * r + y, j * size + z * r + ((x - z) ** 2 - y) % r)
    groups = [range(i * size, (i + 1) * size) for i in range(m)]
    return _result(n, m + 1, order, adj, groups, None)


def _circulant(n, k, m):
    """Достигает диаметра два, когда достаточно двух интервалов шагов.

    ±[0,a] + (2a+1)·[−b,b] покрывает (2a+1)(2b+1) последовательных чисел.
    Длина ≥K²/4, чего достаточно при m≥6 из (m−1)²≥4m. Лишние большие
    шаги отбрасываем, последний сдвиг сокращаем при необходимости до
    ⌊(N−1)/2⌋. Покрытие до ⌊N/2⌋ сохраняется. До K достраиваем
    малыми шагами и, при нечётной степени, антиподами. Каждый класс
    вычетов по m доминирует, так как 2a+1≥m.
    """
    a = k // 4
    width = 2 * a + 1
    b = ((n // 2 - a) + width - 1) // width
    if a + b > k // 2 or width < m:
        return None
    steps = set(range(1, a + 1))
    steps.update(min(x, (n - 1) // 2) for x in range(width, width * b + 1, width))
    for x in range(1, n // 2):
        if len(steps) == k // 2:
            break
        steps.add(x)
    h = pairs(
        chain(
            ((i, (i + x) % n) for i in range(n) for x in steps if x != 1),
            ((i, i + n // 2) for i in range(n // 2) if k % 2),
        )
    )
    return h, layer_coloring._join(n, m + 1, [range(i, n, m) for i in range(m)])


def four_candidate(n, k, w):
    """Точные решения с L=1 и диаметром четыре.

    Для (27,6,4) основание задано 18 орбитами хорд длины три, его
    диаметр два. Нижняя оценка требует именно этого условия, см.
    square_impossible и контрпример при диаметре три в тестах.

    Для (48,7,4) в основании используем ±1,±4,±17,24.

    Пусть S — эти шаги с нулём. Пара слоёв сопоставляет по порядку
    два класса вычетов по модулю 3, т.е. переводом. После вычитания
    перевода и начальной координаты требуется разложить любое смещение
    как сумму ≤3 шагов, у которой некоторая частичная сумма равна c
    по модулю 3 (в этот момент делаем переход). Для c=1 множество
    {1,4,−17}+S+S пропускает только 16,37,40,43. Их дают соответственно
    17−1, 17−4+24, 17−1+24, −4−1 с переходом после второго шага.
    Случай c=2 симметричен, c=0 разрешает переход до первого шага.
    Это же доказывает диаметр основания ≤3. Исключение диаметра два
    при дефекте два и K=7 следует из теоремы 6 статьи
    https://guillermo.com.au/pdfs/BothDegrees.pdf.
    """
    if (n, k, w) == (27, 6, 4):
        shifts = (
            (7, 0, 0),
            (3, 2, 1),
            (1, 6, 1),
            (0, 8, 1),
            (8, 4, 1),
            (1, 5, 0),
            (4, 0, 2),
            (4, 6, 1),
            (6, 7, 2),
            (2, 8, 1),
            (3, 4, 1),
            (6, 3, 0),
            (3, 7, 1),
            (1, 8, 0),
            (2, 5, 1),
            (0, 5, 0),
            (7, 2, 1),
            (1, 5, 2),
        )
        h = pairs((i + 9 * x, j + 9 * ((x + d) % 3)) for i, j, d in shifts for x in range(3))
        e = tuple(
            (n * i + x, n * j + x) for i, j in combinations(range(4), 2) for x in range((i ^ j) - 1, n, 3)
        )
        return h, e
    if (n, k, w) != (48, 7, 4):
        if square_impossible(n, k, w):
            r = k // (w - 2)
            if w >= 5 and _prime(r):
                return _parabola(w - 1, r)
            from . import group_lift

            if special := _circulant(n, k, w - 1) or group_lift.optimal(n, k, w):
                return special
            if w == 4 and n * w <= 4096:
                # На любом гамильтоновом основании три класса по модулю
                # три доминируют благодаря двум соседям по циклу. Для
                # диаметра четыре достаточно пройти 1+1+2 шага. При
                # неудаче старта об отсутствии основания выводов нет.
                from . import _native

                start = _native.search(n, k, 1, 0, (), (), 0, 2, 0, 0, b"", {})
                if start["diameter"] == 2:
                    return pairs(start["chords"]), layer_coloring._join(
                        n, w, [range(i, n, 3) for i in range(3)]
                    )
        return None
    h = tuple((x, y) for x, y in combinations(range(n), 2) if y - x in (4, 17, 24, 31, 44))
    return h, layer_coloring._join(n, w, [range(i, n, 3) for i in range(3)])


def _cross(n, w, left, right):
    """Резервирует по две вершины каждого цвета для каждого другого слоя."""
    free = [(iter(left), iter(right)) for _ in range(w)]
    result = []
    for a, b in combinations(range(w), 2):
        for i, j in product(range(2), repeat=2):
            result.append((a * n + next(free[a][i]), b * n + next(free[b][j])))
    rest = [chain(*row) for row in free]
    for a, b in layer_blocks._fill(w, n - 4 * (w - 1)):
        if a > b:
            a, b = b, a
        result.append((a * n + next(rest[a]), b * n + next(rest[b])))
    return tuple(result)


def construct(n, k, w, h):
    """Проверяет достаточный критерий для фиксированного H через компоненты дополнения."""
    target = 2 * (w - 1)
    if w < 4 or 2 * target > n or 2 * k < n or n * w % 2:
        return None
    parts = split(n, k, h, target)
    return _cross(n, w, *parts) if parts else None


def split(n, k, h, minimum):
    """Делит компоненты дополнения на две части с ≥minimum вершинами в каждой."""
    target = minimum
    if 2 * target > n or 2 * k < n:
        return None
    adj = rebuild(n, k, 1, 0, h)
    unseen = set(range(n))
    subsets = {0: ()}
    while unseen:
        root = min(unseen)
        unseen.remove(root)
        component = [root]
        for x in component:
            new = unseen - adj[x]
            unseen -= new
            component.extend(sorted(new))
        if len(component) > n - target:
            return None
        for size in tuple(subsets):
            total = size + len(component)
            if total in subsets or total > n - target:
                continue
            left = subsets[size] + tuple(component)
            if total >= target:
                return list(left), sorted(set(range(n)) - set(left))
            subsets[total] = left
    return None


def bipartite(n, k):
    """При 2K≥N возвращает хорды и доли полного двудольного подграфа."""
    if 2 * k < n or n * k % 2:
        raise ValueError("Для двудольного остова нужны 2K≥N и чётное NK")
    a = n // 2
    # Для нечётного N степень чётна и обе суммы степеней внутри долей чётны.
    # При чётном N и нечётном произведении a(K−a) делаем обе доли чётными.
    if n % 2 == 0 and a * (k - a) % 2:
        a -= 1
    b = n - a
    missing = [bytearray(n) for _ in range(n)]
    for start, size in ((0, a), (a, b)):
        degree = k - (n - size)
        for i, j in combinations(range(size), 2):
            if not layer_blocks._regular_pair(i, j, size, degree):
                missing[start + i][start + j] = missing[start + j][start + i] = 1
    order = three_dense._cycle(missing)
    h = tuple(
        (i, j)
        for i, j in combinations(range(n), 2)
        if 1 < j - i < n - 1 and not missing[order[i]][order[j]]
    )
    left = [i for i, v in enumerate(order) if v < a]
    right = [i for i, v in enumerate(order) if v >= a]
    return h, left, right


@lru_cache(maxsize=256)
def _cover(s, limit):
    """Проверяемая разностная линейка с соседними отметками 0,1."""
    if s == 3 and limit >= 2:
        return (0, 1)
    if limit * (limit - 1) < s - 1:
        return None
    for degree in range(max(3, (1 + isqrt(4 * s - 3)) // 2), limit + 1):
        marks = layer_geometry._shifts(degree, s)
        if marks:
            a = sorted({x % s for x in marks})
            if a[:2] == [0, 1] and len({(x - y) % s for x in a for y in a}) == s:
                return tuple(a)
    return None


@lru_cache(maxsize=256)
def _multiplier(m, s, k):
    """Межслойная биекция z→tz позволяет заменить A−A на A−tA.

    Берём A={0,...,h−1}. Для любых x,y нужен z с x+z и y+tz в A.
    Это возможно, когда циклические зазоры tA не превосходят h.
    Внутри слоя остаются разности h,...,⌊s/2⌋. Соседним на цикле
    группам добавляем суммы 2h−1,3h−1,... . Каждая даёт разности
    от (i−1)h до ih−1 с A. У группы любой из двух целей есть соседняя
    группа, отличная от обеих исходных. В ней и берём общего соседа.

    В частности, s=t²−1, t≥3, h=t всегда дают взаимно простой множитель
    t и зазоры t,...,t,t−1. При K=(m−1)t+2⌊s/(2t)⌋ все степени точные,
    так что достройка не нужна. С меньшей шириной h покрытие невозможно
    по h²≥s.
    """
    for h in range(isqrt(s - 1) + 1, k // (m - 1) + 1):
        repair = tuple(v + h - 1 for v in range(h, s // 2 + 1, h))
        cost = (m - 1) * h + 2 * len(repair)
        if cost > k or h > s // 2:
            continue
        for t in range(2, s):
            if gcd(t, s) != 1:
                continue
            marks = sorted((t * x) % s for x in range(h))
            if max(b - a for a, b in zip(marks, marks[1:] + [s])) <= h:
                return h, t, repair
    return None


def _cycle(m, s, extra):
    """Строит гамильтонов цикл только по суммам 0,1 и рёбрам к копиям."""
    # В порядке 0,1,−1,2,−2,... соседние метки в сумме дают 0 или 1.
    # Крайние метки дают те же суммы сами с собой. Из каждой строки
    # резервируем вершину для обратного хода. Остальных проходим зигзагом
    # в парах строк. При нечётном s начинаем с отдельной первой строки.
    labels = [((i + 1) // 2 if i % 2 else -i // 2) % s for i in range(s)]
    forward = []
    back = []
    if s % 2:
        forward.extend(i * s for i in [*range(2, m), 0])
        back.append(s)
    for t in range(s // 2):
        x, y = labels[s % 2 + 2 * t : s % 2 + 2 * t + 2]
        back.extend(((-t % m) * s + x, ((1 - t) % m) * s + y))
        for i in range(m - 1):
            # В двух соседних строках концы ребра лежат в разных группах.
            u = (i + 2) % m if i < m - 2 else 1
            v = 0 if i == 0 else i + 1
            forward.extend((((u - t) % m) * s + x, ((v - t) % m) * s + y))
    order = []
    for v in forward + back[::-1]:
        order.append(v)
        if v % s == (v // s) % s and v // s < extra:
            order.append(m * s + v // s)
    return order


def _complete(adj, k, complement=False, classes=None):
    """Достраивает степень, заменяя при необходимости одно добавленное ребро двумя.

    Обязательные рёбра не снимаются. Возвращает False при неудаче, без
    вывода о невозможности существования требуемого регулярного графа.
    """
    n = len(adj)
    free = [n - 1 - k if complement else k - len(row) for row in adj]
    if min(free) < 0:
        return False
    added = [set() for _ in range(n)]

    def available(u, v):
        return (classes is None or classes[u] != classes[v]) and v not in adj[u]

    def edge(u, v):
        adj[u].add(v)
        adj[v].add(u)
        added[u].add(v)
        added[v].add(u)

    order = sorted(range(n), key=lambda x: (-free[x], -len(adj[x])))
    for u in order:
        if not free[u]:
            continue
        choices = sorted(
            (v for v in order if v != u and free[v] and available(u, v)), key=lambda v: -free[v]
        )
        for v in choices[: free[u]]:
            edge(u, v)
            free[u] -= 1
            free[v] -= 1
        while free[u]:
            v = next((x for x in order if x != u and free[x]), u)
            if v == u and free[u] < 2:
                return False
            pair = next(
                (
                    (x, y)
                    for x in order
                    if x not in (u, v) and available(u, x)
                    for y in sorted(added[x])
                    if y not in (u, v) and available(v, y)
                ),
                None,
            )
            if pair is None:
                return False
            x, y = pair
            adj[x].remove(y)
            adj[y].remove(x)
            added[x].remove(y)
            added[y].remove(x)
            edge(u, x)
            edge(v, y)
            free[u] -= 1
            free[v] -= 1
    if complement:
        for i, row in enumerate(added):
            adj[i] = set(range(n)) - row - {i}
    return True


def _binary(n, k, w):
    """Два цвета внутри каждой из m≥5 групп, по ≥2 вершины каждого.

    Между группами i,j соседство задаётся равенством c_i xor c_j = f(i,j).
    Для разных i,j обе величины f(i,l) xor f(j,l) достижимы при l вне
    пары. Для цикла C_m, m≥7, есть сосед ровно одной вершины и несосед
    обеих, для C_5 и пути P_5 с изолированной точкой проверяется напрямую.
    Поэтому любые две вершины разных групп имеют общего соседа. В одной
    группе одноцветные вершины имеют одинаковых базовых соседей, а для
    разноцветных любой дополнительный сосед за пределами группы у одной
    из них служит общим. Требуем наличие такого соседа хотя бы для одного
    из двух цветов. Четыре перехода с разными цветовыми парами позволяют
    пройти между слоями тем же способом, что при разностном покрытии.

    При N=ms, чётном s≥4, достаточно K≥(m−1)s/2+1. Циклический порядок
    групп с нечётной суммой f обходит оба цвета за два оборота. Повторяем
    s/2 раз, меняя представителя. Порядок с чётной суммой f даёт один
    дополнительный 1-фактор. На шаге i→j из текущего цвета c идём к цвету
    1 xor c xor f(i,j), затем выходим из j другим цветом. Это покрывает
    каждый цвет ровно раз. Прочие степени до K<N/2 добираем внутри групп.
    При 2K≥N вызывающая функция уже применила двудольное построение.
    """
    m = w - 1
    s, r = divmod(n, m)
    if m < 5 or s < 4 or not n - s < 2 * k < n:
        return None

    def sign(i, j):
        if m == 6:
            return abs(i - j) == 1 and max(i, j) < 5
        return abs(i - j) in (1, m - 1)

    adj = [set() for _ in range(n)]

    def edge(u, v):
        adj[u].add(v)
        adj[v].add(u)

    groups = []
    classes = []
    # В нечётных группах чередуем избыток цветов для выравнивания степеней.
    turn = 0
    for i in range(m):
        size = s + (i < r)
        a = size // 2 + (size % 2 and turn % 4 in (0, 3))
        turn += size % 2
        first = len(classes)
        group = [list(range(first, first + a)), list(range(first + a, first + size))]
        for j, other in enumerate(groups):
            for c in range(2):
                for u, v in product(group[c], other[c ^ sign(i, j)]):
                    edge(u, v)
        groups.append(group)
        classes.extend([i] * size)

    if r == 0 and not s % 2:
        straight = list(range(m))
        # Для C_m перестановка меняет ровно три шага по циклу на диагонали.
        alternate = straight[:-3] + [m - 2, m - 1, m - 3]
        if m == 6:
            alternate = [0, 1, 2, 3, 5, 4]
        odd, even = (straight, alternate) if m % 2 else (alternate, straight)
        order = []
        c = 0
        for t in range(s // 2):
            for i, j in zip(odd * 2, (odd[1:] + odd[:1]) * 2):
                order.append(groups[i][c][t])
                c ^= sign(i, j)
        for i, j in zip(even, even[1:] + even[:1]):
            d = c ^ sign(i, j)
            for u, v in zip(groups[i][c], groups[j][1 - d]):
                edge(u, v)
            c = d
        extra = k - (m - 1) * (s // 2) - 1
        for i in range(m):
            for x, y in combinations(range(s), 2):
                if layer_blocks._regular_pair(x, y, s, extra):
                    edge(i * s + x, i * s + y)
    else:
        if any(min(len(adj[a[0]]), len(adj[b[0]])) >= k for a, b in groups):
            return None
        if not _complete(adj, k, classes=classes):
            return None
        try:
            order = three_dense._cycle([bytearray(j not in row for j in range(n)) for row in adj])
        except ValueError:
            # Условие Дирака не гарантировано. При неудаче продолжаем поиск.
            return None
    ports = [a[:2] + b[:2] + a[2:] + b[2:] for a, b in groups]
    perm = list(range(n))
    for row in ports:
        perm[row[1]], perm[row[2]] = row[2], row[1]
    return _result(n, w, order, adj, ports, perm)


@lru_cache(maxsize=32)
def candidate(n, k, w):
    """Возвращает точные хорды и переходы при L=1 либо None без вывода."""
    if w < 4 or n * w % 2 or n * k % 2 or k >= n - 1:
        return None
    m = w - 1
    if n >= 4 * m and 2 * k >= n:
        h, left, right = bipartite(n, k)
        return h, _cross(n, w, left, right)
    s, extra = divmod(n, m)
    if s < 3:
        return None
    a = _cover(s, k // (m - 1))
    multiplier = 1
    repair = ()
    if not a:
        special = None if extra else _multiplier(m, s, k)
        if not special:
            return _binary(n, k, w)
        width, multiplier, repair = special
        a = tuple(range(width))
    groups = [list(range(i * s, (i + 1) * s)) + ([m * s + i] if i < extra else []) for i in range(m)]
    order = _cycle(m, s, extra)
    adj = [set() for _ in range(n)]

    def edge(x, y):
        adj[x].add(y)
        adj[y].add(x)

    for i, j in combinations(range(m), 2):
        for v in groups[i]:
            x = v - i * s if v < m * s else i % s
            for z in a:
                y = (z - x) % s
                edge(v, j * s + y)
                if y == j % s and j < extra:
                    edge(v, m * s + j)
    for i in range(extra):
        edge(i * s + i % s, m * s + i)
    if extra or repair:
        for i in range(m):
            for z in repair:
                for x in range(s):
                    edge(i * s + x, (i + 1) % m * s + (z - x) % s)
        if not _complete(adj, k, complement=2 * k >= n):
            return _binary(n, k, w)
    else:
        # Каждый дополнительный сдвиг между двумя группами даёт 1-фактор.
        # При нечётном m и нечётном остатке s чётно, резервируем одну
        # степень внутри групп. Остаток сверх межгрупповой ёмкости также
        # добираем циркулянтом в каждой группе.
        cross = min((m - 1) * s, k)
        if m * cross % 2 or s * (k - cross) % 2:
            cross -= 1
        full, part = divmod(cross, m - 1)
        more = sorted(set(range(s)) - set(a))
        for i, j in combinations(range(m), 2):
            count = full - len(a) + layer_blocks._regular_pair(i, j, m, part)
            for z in more[:count]:
                for v in range(s):
                    edge(i * s + v, j * s + (z - v) % s)
        for i in range(m):
            for x, y in combinations(range(s), 2):
                if layer_blocks._regular_pair(x, y, s, k - cross):
                    edge(i * s + x, i * s + y)
    perm = [v // s * s + (v * multiplier) % s for v in range(n)] if multiplier != 1 else None
    return _result(n, w, order, adj, groups, perm)


def _result(n, w, order, adj, groups, perm):
    """Нумерует вершины по циклу и переставляет цели переходов внутри групп."""
    pos = [0] * n
    for i, v in enumerate(order):
        pos[v] = i
    h = pairs(
        (pos[u], pos[v])
        for u, row in enumerate(adj)
        for v in row
        if u < v and 1 < abs(pos[u] - pos[v]) < n - 1
    )
    e = layer_coloring._join(n, w, [[pos[v] for v in group] for group in groups])
    if perm is not None:
        e = tuple((u, v // n * n + pos[perm[order[v % n]]]) for u, v in e)
    return h, e
