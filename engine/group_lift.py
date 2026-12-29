"""Достижение диаметра три со свободным основанием при L=1.

Пусть r=p^e, p — нечётное простое, m≥(p+3)/2. Для W=m+1, N=mr²,
K=(m−1)r строим D(H)=D=3. Нижняя граница следует из того, что за
два шага вне своего слоя достижимо не более 2K+1<Nm вершин.
При доказанном требовании D(H)=2 построение применять нельзя,
см. unequal_groups.square_impossible.

Координаты группы лежат в R², R=F_p[t]/(t^e). У каждой пары групп
задаём с каждой стороны систему линейных координат (X,Y) над F_p.
Смежность задаётся Y+Y'=tXX'. На последовательных парах групп можно
заменить знаки координат, чтобы получить Y−Y'=tXX'. При фиксированной
точке для каждого X' есть ровно один Y', поэтому степень равна K.

Две точки одной группы имеют общего соседа в заданной другой группе
ровно при разрешимости уравнения ΔY=tΔX·z. Для различных точек это
равносильно v(ΔY)>v(ΔX), где v есть индекс младшего ненулевого
коэффициента, v(0)=e. Действительно, ненулевой элемент есть t^v,
умноженное на обратимый. Значит форма Y должна аннулировать первый
ненулевой вектор коэффициентов разности двух точек. В каждой группе
используем лишь половину направлений Y. Пары с необслуженным направлением
не имеют общего соседа, и внутри группы нет рёбер.

У двух точек разных групп есть общий сосед в третьей. Для этого нужны
две независимые формы Y на его группе. По модулю t получаем обратимую
систему из двух линейных уравнений. На каждом следующем шаге правая
часть с множителем t уже известна по младшим коэффициентам. Группу
можно взять следующей по циклу за одной из исходных и отличной от обеих.
Форма к предшественнику равна x, а к любой другой группе не кратна x.
Поэтому в основании расстояния между группами ≤2, а в одной группе ≤3.

Выделенные группы двух слоёв сопоставляем линейной биекцией J, меняющей
выбранные направления на остальные. Если обе цели лежат в выделенных
группах, переводим их в одну нумерацию. Для различных меток аннулирующая
форма существует либо до перехода, либо после него. Совпадающие метки
связаны напрямую. Если одна цель в выделенной группе, достаточно
перехода и двух шагов в другом слое между группами. Для двух целей вне
выделенных групп путь с одним шагом с каждой стороны перехода задаётся
той же системой с независимыми формами, одна из которых перенесена по J.
"""

from itertools import combinations, product
from math import isqrt

from . import unequal_groups
from .codec import pairs


def _parameters(n, k, w):
    if not unequal_groups.square_impossible(n, k, w):
        return None
    r = k // (w - 2)
    if not r % 2:
        return None
    p = next((d for d in range(3, isqrt(r) + 1, 2) if r % d == 0), r)
    if 2 * (w - 1) < p + 3:
        return None
    e, q = 0, r
    while q % p == 0:
        q //= p
        e += 1
    return (p, e) if q == 1 else None


class _Ring:
    """Номер элемента хранит коэффициенты полинома как цифры по основанию p."""

    def __init__(self, p, e):
        self.p, self.e, self.r = p, e, p**e
        powers = [p**i for i in range(e)]
        digits = [[x // a % p for a in powers] for x in range(self.r)]
        self.add = [[sum((a + b) % p * c for a, b, c in zip(x, y, powers)) for y in digits] for x in digits]
        self.neg = [row.index(0) for row in self.add]
        self.scale = [[sum(a * b % p * c for b, c in zip(x, powers)) for x in digits] for a in range(p)]
        # Нужен только полином tXY, его свободный коэффициент равен нулю.
        self.shifted = [[0] * self.r for _ in digits]
        for x, y in product(range(self.r), repeat=2):
            for h in range(1, e):
                coef = sum(digits[x][i] * digits[y][h - 1 - i] for i in range(h))
                self.shifted[x][y] += coef % p * powers[h]


def _directions(m, ring):
    """Формы x+ay, где a=p обозначает y. Индекс есть смещение групп.

    Берём J=[[1,1],[d−1,−1]] при невычете d. Тогда J²=dI и действие
    на направлениях по парам без неподвижных точек. Берём обе оси из
    разных пар и по одной форме из остальных. Для лишних групп повторяем
    y, чтобы x оставалась только у предшественника.
    """
    p = ring.p
    d = next(u for u in range(2, p) if pow(u, (p - 1) // 2, p) == p - 1)
    # Образы x,y имеют коэффициенты 1 и −1/(d−1) соответственно.
    seen = {1, -pow(d - 1, -1, p) % p}
    slopes = [None, p]
    for a in range(1, p):
        if a not in seen:
            slopes.append(a)
            seen.add((1 - a) * pow(1 + (d - 1) * a, -1, p) % p)
    slopes.extend([p] * (m - 1 - len(slopes)))
    slopes.append(0)
    return slopes, d


def _cycle(m, ring):
    """Гамильтонов цикл по группам 0,...,m−1 за r² оборотов.

    Нумеруем обороты перемежающимися цифрами a₀,b₀,a₁,b₁,... от младших.
    Переход к следующему обороту согласован с редукциями mod t^h. При
    фиксированном b первая координата d следующего оборота есть биекция
    по a на каждой редукции (сложение с переносом, обратимое по цифрам).

    На каждом обороте первые координаты x групп равны a,b,a,b,...,
    при нечётном m добавляем d+b. Поэтому в каждой группе пара (x,x')
    с первой координатой следующей вершины есть биекция по (a,b) на
    каждой редукции. На стыке оборотов это (b,d) либо (d+b,d).
    Для второй координаты нужно y=x'+txy'. Начиная с y=x', за e−1
    итераций получаем решение одновременно на всём цикле. Поправка
    к x' в любой цифре зависит только от младших цифр (a,b), поэтому
    (x,y) также биективно по индукции по числу цифр.
    """
    p, e, r = ring.p, ring.e, ring.r
    pairs = range(r * r)
    first = [sum(n // p ** (2 * i) % p * p**i for i in range(e)) for n in pairs]
    xs = []
    for n in pairs:
        a = first[n]
        b = sum(n // p ** (2 * i + 1) % p * p**i for i in range(e))
        xs.extend([a, b] * (m // 2))
        if m % 2:
            xs.append(ring.add[first[(n + 1) % (r * r)]][b])
    following = xs[1:] + xs[:1]
    ys = following
    for _ in range(e - 1):
        ys = [ring.add[u][ring.shifted[x][v]] for x, u, v in zip(xs, following, ys[1:] + ys[:1])]
    return [i % m * r * r + x * r + y for i, (x, y) in enumerate(zip(xs, ys))]


def candidate(n, k, w):
    """Возвращает пару (хорды, переходы) при L=1 без условия оптимальности H."""
    if w >= 5 and w % 2 and unequal_groups.square_impossible(n, k, w):
        r = k // (w - 2)
        if r in _BINARY and w - 1 >= r // 2 + 2:
            return _even(w - 1, r)
    params = _parameters(n, k, w)
    if not params:
        return None
    ring = _Ring(*params)
    m, p, r = w - 1, ring.p, ring.r
    size = r * r
    add, neg, scale, shifted = ring.add, ring.neg, ring.scale, ring.shifted
    slopes, d = _directions(m, ring)
    adj = [set() for _ in range(n)]

    def edge(u, v):
        adj[u].add(v)
        adj[v].add(u)

    def point(i, slope, x, y):
        # Обратная замена из (X,Y)=(y,x+ay) или (x,y).
        if slope != p:
            x, y = add[y][neg[scale[slope][x]]], x
        return i * size + x * r + y

    for i in range(m):
        j = (i + 1) % m
        # y−x'=txy', где (x,y) и (x',y') — исходные координаты.
        for x, y, z in product(range(r), repeat=3):
            u = add[y][neg[shifted[x][z]]]
            edge(i * size + x * r + y, j * size + u * r + z)
    for i, j in combinations(range(m), 2):
        if min(j - i, m + i - j) == 1:
            continue
        a, b = slopes[j - i], slopes[m + i - j]
        for x, y, z in product(range(r), repeat=3):
            edge(point(i, a, x, y), point(j, b, z, add[shifted[x][z]][neg[y]]))
    groups = [range(i * size, (i + 1) * size) for i in range(m)]
    perm = [
        i * size + add[x][y] * r + add[scale[d - 1][x]][neg[y]]
        for i, x, y in product(range(m), range(r), range(r))
    ]
    return unequal_groups._result(n, w, _cycle(m, ring), adj, groups, perm)


# Неприводимые многочлены X²+X+1, X³+X+1 и X⁴+X+1 над F₂.
_BINARY = {4: 0b111, 8: 0b1011, 16: 0b10011}


def _binary_field(r):
    """Таблицы поля, где двоичный разряд есть коэффициент многочлена."""
    modulus = _BINARY[r]

    def multiply(x, y):
        value = 0
        while y:
            if y & 1:
                value ^= x
            y >>= 1
            x <<= 1
            if x >= r:
                x ^= modulus
        return value

    return (
        [[x ^ y for y in range(r)] for x in range(r)],
        [[multiply(x, y) for y in range(r)] for x in range(r)],
    )


def _even(m, r):
    """Диаметр три при r=2^e≥4 и чётном m≥r/2+2.

    В F_r есть r+1 направлений. Назначаем половине групп набор S из r/2
    направлений, второй половине набор T из r/2+1 направлений так, что
    S и TJ дополняют друг друга. Для J=[[1,1],[1,d]], d вне {0,1},
    образы x и y отличны от осей. Включаем x и y в S, исключаем их образы.
    Тогда T тоже содержит обе оси. Во всех группах x указывает только на
    предшественника, y на преемника, лишние места заполняем копиями y.

    Смежность задаётся равенством форм, как при e=1 в нечётном построении.
    Между разными группами расстояние ≤2 через независимые формы, внутри
    группы некоторые направления отсутствуют, значит диаметр основания три.
    Направляем полный граф слоёв по шагам 1,...,m/2 по модулю m+1.
    Из группы типа S каждого слоя идём в группу типа T другого слоя по J.
    Поскольку S и TJ дополняют друг друга, работает тот же разбор путей,
    что и в начале модуля. Формула справедлива на любом таком поле.
    В пределах NW≤4096 нужны порядки 4 и 8.
    """
    _, mul = _binary_field(r)
    size, half = r * r, m // 2
    n, w = size * m, m + 1
    # Номер 2 в двоичной нумерации поля обозначает элемент X, отличный от 0,1.
    d = 2

    def image(a):
        u, v = (0, 1) if a == r else (1, a)
        x, y = u ^ v, u ^ mul[d][v]
        return mul[x].index(y) if x else r

    s = [0, r, *range(3, r // 2 + 1)]
    t = [0, r, *(a for a in range(1, r) if image(a) not in s)]
    slopes = [row + [r] * (m - 1 - len(row)) for row in (s, t)]

    def fibers(i, j):
        a = slopes[i // half][((j - i) % m) % (m - 1)]
        rows = [[] for _ in range(r)]
        for x, y in product(range(r), repeat=2):
            z = y if a == r else x ^ mul[a][y]
            rows[z].append(i * size + x * r + y)
        return rows

    # Порядок обхода при чётном m тот же, что у _cycle без поправки.
    order = []
    for a, b in product(range(r), repeat=2):
        next_a = (a + (b == r - 1)) % r
        row = [(a, b), (b, a)] * (half - 1) + [(a, b), (b, next_a)]
        order.extend(i * size + x * r + y for i, (x, y) in enumerate(row))
    pos = [0] * n
    for i, v in enumerate(order):
        pos[v] = i
    h = pairs(
        (pos[u], pos[v])
        for i, j in combinations(range(m), 2)
        for a, b in zip(fibers(i, j), fibers(j, i))
        for u, v in product(a, b)
        if 1 < abs(pos[u] - pos[v]) < n - 1
    )
    e = pairs(
        (
            layer * n + pos[j * size + x * r + y],
            ((layer + j + 1) % w) * n + pos[(j + half) * size + (x ^ y) * r + (x ^ mul[d][y])],
        )
        for layer, j, x, y in product(range(w), range(half), range(r), range(r))
    )
    return h, e


def _determinant(m, r):
    """Построение через проективную прямую для m≥4.

    Пусть q=r+1 или q=2r+1 есть порядок поля. Здесь нужны лишь простые q.
    Делим группы на две стороны по ≥2 группы. Вершина задана группой,
    номером x от 0 до r−1 и значением y из мультипликативной группы поля
    при q=r+1, из её фактора по {±1} при q=2r+1. В обоих случаях |Y|=r.
    Группы одной стороны смежны по равенству x. На разных сторонах
    соединяем по yy'=det(P,Q), заменяя ноль на единицу. Слева P, справа
    Q — выбранные представители проективных точек по (группа,x).
    В каждой чужой группе ровно r соседей. Путь между сторонами требует
    ≤2 шагов, поскольку можно сначала выбрать произвольное y в другой
    группе своей стороны. При одинаковом x на одной стороне хватает
    прямого ребра либо общего соседа в другой группе этой стороны.

    Для разных x метки P и P' на одной стороне различны. Отношение
    det(P,Q)/det(P',Q) есть проективная биекция по Q. Нужно получить
    значение y/y' для существования общего соседа на другой стороне.
    При q=r+1 там представлены все q+1 точек, и ненулевое конечное
    отношение достигается без замены нулей. При q=2r+1 метки на каждой
    стороне суть ±(x+1), т.е. отсутствуют лишь 0 и ∞. Для них значения
    отношения равны P/P' и 1, лежащим в разных классах, так как P≠±P'.
    Поэтому в каждом классе из двух значений остаётся хотя бы одно.
    Тем самым диаметр основания два. Каждая группа доминирует, что
    вместе с square_impossible доказывает диаметр четыре.
    """
    q = r + 1
    if not unequal_groups._prime(q):
        q = 2 * r + 1
        if not unequal_groups._prime(q):
            return None

    def label(i, x):
        second = i in (1, 3)
        if q == r + 1:
            # Вторая группа на стороне добавляет r и q (бесконечность).
            return r + x if second and x < 2 else x
        return q - x - 1 if second else x + 1

    def det(i, x, j, z):
        a, b = label(i, x), label(j, z)
        if a == q:
            return 1
        if b == q:
            return q - 1
        return (a - b) % q or 1

    n = m * r * r
    adj = [set() for _ in range(n)]
    inv = [pow(y + 1, -1, q) for y in range(r)]
    # Индекс y кодирует представителя y+1.
    quotient = [
        [(v if q == r + 1 else min(v, q - v)) - 1 for v in (a * u % q for u in inv)] for a in range(q)
    ]

    def edge(u, v):
        adj[u].add(v)
        adj[v].add(u)

    for i, j in combinations(range(m), 2):
        if (i < 2) == (j < 2):
            for x, y, z in product(range(r), repeat=3):
                edge((i * r + x) * r + y, (j * r + x) * r + z)
        else:
            for x, z in product(range(r), repeat=2):
                for y, t in enumerate(quotient[det(i, x, j, z)]):
                    edge((i * r + x) * r + y, (j * r + z) * r + t)

    # На каждой стороне при фиксированном x полный многодольный граф.
    # Обходим все его группы r раз. Конец имеет y=1, а начало выбираем
    # смежным с концом предыдущей стороны по детерминанту.
    order = []
    for x in range(r):
        left = quotient[det(0, x, m - 1, (x - 1) % r)][0]
        right = quotient[det(1, x, 2, x)][0]
        for side, start in ((range(2), left), (range(2, m), right)):
            for step in range(r):
                for i in side:
                    y = (start + step if i == side.start else step + 1) % r
                    order.append((i * r + x) * r + y)
    groups = [range(i * r * r, (i + 1) * r * r) for i in range(m)]
    return unequal_groups._result(n, m + 1, order, adj, groups, None)


def optimal(n, k, w):
    """Достигает (D(H),D)=(2,4) в дополнительных конструктивных сериях.

    Внутренние группы F_r². В каждой склеиваем точки с одинаковым x
    в клику. Между группами действует y+y'=xx', кроме пар с циклическим
    шагом ⌊m/2⌋. На исключительных парах оставляем тождественный переход.
    При нечётном m к нему добавляем ещё ⌊(r−1)/2⌋ сдвигов по y, а при
    чётном r и нечётном m ещё один 1-фактор в каждой группе между кликами.
    При чётном m степень равна (r−1)+(m−2)r+1, при нечётном равна
    (r−1)+(m−3)r+2⌈r/2⌉+[r чётно]. Обе равны (m−1)r.

    У обычной пары групп достаточно клики и одного межгруппового ребра.
    При исключительной паре или одной группе для x≠x' вычитание уравнений
    задаёт общего соседа через третью группу с двумя обычными связями.
    При чётном m подходит любая третья, при нечётном исключительные пары
    образуют цикл, так что остаётся не менее m−4 вариантов. При равных x
    достаточно клики и тождественного ребра. Каждая группа доминирует,
    поэтому до нужного перехода ≤1 шага, после ≤2. Нижняя оценка четыре
    из square_impossible. Для обычных пар это стандартное соотношение
    инцидентности точек и прямых над полем.
    """
    if not unequal_groups.square_impossible(n, k, w):
        return None
    m, r = w - 1, k // (w - 2)
    if m == 3:
        if r in (8, 16):
            from . import vertical

            return vertical.candidate(n, k, w)
        return None
    if r in _BINARY:
        add, mul = _binary_field(r)
    elif r == 9:
        add, mul = unequal_groups._field(r)
    else:
        return _determinant(m, r)
    neg = [row.index(0) for row in add]
    adj = [set() for _ in range(n)]
    size = r * r

    def edge(u, v):
        adj[u].add(v)
        adj[v].add(u)

    def complement(x, z, y):
        return add[mul[x][z]][neg[y]]

    # Клики в порядке (x,i). Вход следующей не должен вынудить
    # выход из текущей через её вход. Для последней исключаем также
    # конфликт с фиксированной первой кликой, всего ≤2 запретов.
    cells = list(product(range(r), range(m)))
    entries = [0]
    for j in range(1, len(cells)):
        x, z = cells[j - 1][0], cells[j][0]
        forbidden = {complement(x, z, entries[-1])}
        if j == len(cells) - 1:
            forbidden.add(complement(z, 0, 0))
        entries.append(next(y for y in range(r) if y not in forbidden))
    order = []
    for j, (x, i) in enumerate(cells):
        offset = i * size + x * r
        for u, v in combinations(range(offset, offset + r), 2):
            edge(u, v)
        if m % 2 and not r % 2 and not x % 2:
            for y in range(r):
                edge(offset + y, offset + r + y)
        nxt = (j + 1) % len(cells)
        a, b = entries[j], complement(x, cells[nxt][0], entries[nxt])
        order.append(offset + a)
        order.extend(offset + y for y in range(r) if y != a and y != b)
        order.append(offset + b)
    for i, j in combinations(range(m), 2):
        if min(j - i, m - j + i) == m // 2:
            count = (r + 1) // 2 if m % 2 else 1
            for x, y, d in product(range(r), range(r), range(count)):
                edge(i * size + x * r + y, j * size + x * r + (y + d) % r)
        else:
            for x, y, z in product(range(r), repeat=3):
                edge(i * size + x * r + y, j * size + z * r + complement(x, z, y))
    groups = [range(i * size, (i + 1) * size) for i in range(m)]
    return unequal_groups._result(n, w, order, adj, groups, None)
