"""Два шага при L=W−1, N=2K+W−1, W≥4.

Из каждой вершины ровно (W−1)(1+2K)+(W−1)(W−2)=(W−1)N путей с
выходом из слоя за один или два шага без немедленного возврата. При
диаметре два концы этих путей покрывают чужие слои без повторов.
Два соседа одной вершины в одном чужом слое дали бы лишний возврат.
Поэтому между слоями стоят совершенные паросочетания P_ij, а диаметр
внутри основания H обязан быть два.

Пусть A — матрица смежности всего графа. В A²+A все внедиагональные
блоки равны J (все единицы), диагональные равны C+(W−1)I, где
C=H²+H. Из A(A²+A)=(A²+A)A следует CP_ij=P_ij C, поскольку все
слагаемые с J сокращаются по регулярности. Для каждого собственного
значения t матрицы C на ортогональном дополнении констант его подпространство
E инвариантно относительно H и паросочетаний. На W копиях E оператор
A²+A равен (t+W−1)I. Положим Y=2H+I. Сравнение следов на этих пространствах
даёт Wαd=βe, где d²=1+4t, e²=d²+4(W−1), а α и β — разности кратностей
положительного и отрицательного корней у Y и 2A+I соответственно.

При ненулевом вкладе αd отсюда t рационально, значит цело как корень
приведённого целочисленного многочлена. Пространство E задано рациональными
уравнениями, поэтому след αd рационален. Значит d,e рациональны и целы,
оба нечётны. Таким образом W−1 кратно двум, поскольку e²−d² кратно 8.
Ненулевой вклад есть, ведь сумма αd равна N−(2K+1)=W−2.

Для нечётного W перебираем r=(e−d)/2, s=(e+d)/2 по rs=W−1. Вклад
α кратен e/НОД(e,Wd). Из связности H исключено повторное значение K,
значит d≤2K−1. Второй следовой тест использует
tr Y³=N(12K+1)+48·число треугольников H. Вычитая вклад констант,
получаем необходимую целочисленную комбинацию пар (αd,αd³) и (0,48).
Её определитель с любым из образующих кратен НОД попарных определителей.

Совместим два слоя по их паросочетанию, получим H и H' с одинаковыми
матрицами C. Оставшиеся переходы через третий слой задают простой
граф B=J−I−H−H' степени D=W−2. На каждом E имеем B=−(Y+Y')/2.
Положим T=(Y−Y')/2. Тогда TB=−BT и T²=d²I−B². У B на E значения
с модулем меньше d попарно противоположны с равными кратностями,
поскольку T обратимо между соответствующими подпространствами.
Из tr(B|E)=−αd остаётся разность кратностей у −d и d, равная α.

С учётом константы разность кратностей у D и −D равна 1−α_D.
Это число недвудольных компонент B. Действительно, квадратичные
формы DI±B суть суммы квадратов (x_u±x_v)² по рёбрам, поэтому
на связной компоненте ядро DI−B состоит из констант, а у DI+B
нет ненулевого ядра без правильной двуцветной раскраски.
Если α_D=1, то B двудолен и его спектр симметричен, прочие α равны нулю.
Каждая компонента имеет хотя бы 2D вершин. При N<4D компонента одна
и собственное значение −D простое (смена знака на одной доле меняет
B на −B). Оно получено на E с d=D. Для знакового вектора z долей
T²z=0 даёт Tz=0 по симметрии T. Значит Yz=Dz, у каждой вершины
разность числа соседей своей и чужой доли в H равна (D−1)/2.
Поэтому K≡(D−1)/2 (mod 2), то есть N/2 нечётно.

Усиление запрета для чётного W. В этом абзаце K целое, L=W−1,
N=2K+L. Достаточно средней внутренней степени K и внешней степени L
в каждой вершине. Внутренние графы могут различаться и не обязаны быть
регулярными. Действительно, суммирование по источникам даёт всё тот же
точный предел NW·LN для числа путей к чужим слоям. Оба порядка
внутреннего и внешнего шага дают по L·NW·K путей. Поэтому вновь есть
паросочетания и каждый чужой конец достигнут единственным способом.

Обозначим через F внешнюю матрицу, через Z=2(A−F)+I внутренний оператор,
через M матрицу из единичных по значениям межслойных блоков и нулей
внутри слоёв. Условие единственности и паросочетания дают
ZF+FZ=2(M−F²+LI), (2A+I)²=Z²+4M+4LI. Так как FM=MF, Z коммутирует с F².
На U=ker(F²−L²I) базис составляют индикаторы компонент F (значение L)
и знаковые векторы двудольных компонент (−L), по тем же квадратичным
формам, что выше. На U матрица M равна нулю вне глобальной константы,
где её значение LN. Действительно, на константах отдельных слоёв F
действует как J−I, а на их ортодополнении M=0. Для единичного вектора
Fx=λx в U имеем λ⟨Zx,x⟩=⟨Mx,x⟩−L(L−1). Поэтому
tr(Z|U)=N−(L−1)c, где c — число недвудольных компонент F.

Ограничение U на каждый слой инъективно. Паросочетания сохраняют
компоненты и меняют знаки, а обход трёх слоёв возвращает в исходный
слой с противоположным знаком. Обе доли каждой двудольной компоненты
в каждом слое равномощны. В частности c>0, поскольку N нечётно.
Пусть V — прямая сумма этих ограничений по всем слоям. Она инвариантна
относительно F по паросочетаниям. Поскольку Z блочно-диагональна и
сохраняет U, на каждом ограничении она подобна Z|U. Значит
tr(Z|V⊥)=NW−W tr(Z|U)=W(L−1)c>0.

Индикаторы слоёв лежат в V, поэтому на V⊥ имеем M=0. В каждом собственном
пространстве Z² внутри V⊥ операторы Z и 2A+I имеют одинаковый след.
Оба сохраняют его в силу (2A+I)²=Z²+4LI на V⊥, а их разность 2F имеет нулевой след,
так как пространство разбито по слоям. При ненулевом следе получаем
αd=βe≠0, e²−d²=4L, значит d² рационально. Поскольку V имеет рациональный
базис, соответствующее собственное пространство также рационально.
Его след у Z рационален, значит d и e рациональны. Это модули чисел
вида 2λ+1 для собственных значений целочисленных матриц, поэтому оба
нечётные целые, что невозможно для нечётного L.

Следствие для графа общей регулярной степени R=K+L. Достаточно даже
средней внешней степени не выше L. При внутренних степенях k_u число
путей к чужим слоям не превосходит ∑_u (R²−k_u²) ≤ NW(R²−K²)=NW·LN.
Равенство в неравенстве для суммы квадратов требует k_u=K для всех u,
после чего действует доказанный запрет.
"""

from itertools import combinations
from math import gcd, isqrt


def _det(u, v):
    """Определитель двух столбцов при проверке следов."""
    return u[0] * v[1] - u[1] * v[0]


def impossible(n, k, w):
    """Проверяет запреты для W≥4. Вызывающая сторона проверяет L=W−1."""
    if w < 4 or k < 3 or n != 2 * k + w - 1 or n * k % 2:
        return False
    if w % 2 == 0 or n > k * k + 1:
        return True
    if (n, k) == (10, 3):
        # Равенство Мура исключает 3- и 4-циклы. Вдоль гамильтонова C10 хорды
        # имеют длины 4 или 5, хотя бы одна 5 (пять чётных вершин). Пусть 0–5.
        # Тогда 1–7 и 9–3 вынуждены, затем 6–2, но 1–2–6–7 образуют C4.
        return True
    generators = [(0, 48)]
    periods = []
    for r in range(1, isqrt(w - 1) + 1):
        s, rem = divmod(w - 1, r)
        d, e = s - r, s + r
        if rem or d % 2 == 0 or d >= 2 * k:
            continue
        period = e // gcd(e, w * d)
        if period <= n - 1:
            periods.append((d, period))
            generators.append((period * d, period * d**3))
    if len(generators) == 1:
        return True
    modulus = gcd(*(_det(u, v) for u, v in combinations(generators, 2)))
    target = (w - 2, n * (12 * k + 1) - (2 * k + 1) ** 3)
    if any(_det(target, u) % modulus for u in generators):
        return True
    return _moment_obstruction(n, k, w - 2, periods)


def _moment_obstruction(n, k, degree, periods):
    """Исключает все целочисленные дисбалансы α по необходимым условиям.

    На E есть не менее |α| собственных значений B модуля d. Поэтому
    ∑|α|d² ≤ tr B²−D² = D(N−D). Попарно противоположные значения
    взаимно уничтожаются в нечётных моментах, tr B³=D³−∑αd³.
    У простого графа степени a кубический след кратен шести и не
    превосходит Na(a−1), поскольку первый шаг имеет a вариантов,
    второй не возвращается сразу, а последний однозначен.

    Последний коэффициент определяет равенство ∑αd=D. Выбираем его
    с самым широким диапазоном. При выходе за бюджет дополнительный
    тест воздерживается от вывода. При NW≤4096 вариантов не более 299.
    """
    budget = degree * (n - degree)
    bounds = []
    for d, period in periods:
        limit = min(n - 1, budget // (d * d)) // period
        if limit:
            bounds.append((limit, d, period))
    bounds.sort()
    possibilities = 1
    for limit, _, _ in bounds[:-1]:
        possibilities *= 2 * limit + 1
        if possibilities > 65_536:
            return False

    def feasible(i, need, cube, left):
        if i == len(bounds):
            h8 = cube + (2 * k + 1) ** 3 - n * (12 * k + 1)
            b3 = degree**3 - cube
            return (
                need == 0
                and 0 <= h8 <= 8 * n * k * (k - 1)
                and not h8 % 48
                and 0 <= b3 <= n * degree * (degree - 1)
                and not b3 % 6
            )
        limit, d, period = bounds[i]
        if i == len(bounds) - 1:
            if need % (period * d):
                return False
            values = [need // d]
        else:
            values = range(-limit * period, limit * period + 1, period)
        for alpha in values:
            cost = abs(alpha) * d * d
            if abs(alpha) > n - 1 or cost > left:
                continue
            if d == degree:
                if not 0 <= 1 - alpha <= n // (degree + 1):
                    continue
                if alpha == 1 and n < 4 * degree and n % 4 == 0:
                    continue
            if feasible(i + 1, need - alpha * d, cube + alpha * d**3, left - cost):
                return True
        return False

    return not feasible(0, degree, 0, budget)


def _prime_power(q):
    """Возвращает характеристику и размерность конечного поля, если они существуют."""
    p = next((i for i in range(2, isqrt(q) + 1) if q % i == 0), q)
    degree = 0
    while q % p == 0:
        q //= p
        degree += 1
    return (p, degree) if q == 1 else None


def _remainder(poly, divisor, p):
    """Остаток многочлена по модулю приведённого делителя над F_p."""
    values = list(poly)
    size = len(divisor) - 1
    while len(values) > size:
        factor = values.pop()
        for i in range(size):
            values[len(values) - size + i] -= factor * divisor[i]
    return tuple(c % p for c in values)


def _field(q, p, degree):
    """Строит таблицы сложения и умножения для всех простых степеней q."""
    if degree == 1:
        return (
            [[(i + j) % p for j in range(p)] for i in range(p)],
            [[i * j % p for j in range(p)] for i in range(p)],
        )
    powers = [p**i for i in range(degree)]
    vectors = [tuple(x // place % p for place in powers) for x in range(q)]
    # У приводимого многочлена степени d есть делитель степени не более d/2.
    divisors = [v[:i] + (1,) for i in range(1, degree // 2 + 1) for v in vectors[: p**i]]
    modulus = next(v + (1,) for v in vectors if all(any(_remainder(v + (1,), f, p)) for f in divisors))

    def encode(v):
        """Кодирует коэффициенты в порядке от свободного члена к старшему."""
        return sum(a * b for a, b in zip(v, powers, strict=True))

    def multiply(x, y):
        """Умножает две координаты в базисе степеней корня modulus."""
        result = [0] * (2 * degree - 1)
        for i, a in enumerate(x):
            for j, b in enumerate(y):
                result[i + j] += a * b
        return encode(_remainder(result, modulus, p))

    add = [[encode((a + b) % p for a, b in zip(x, y, strict=True)) for y in vectors] for x in vectors]
    mul = [[multiply(x, y) for y in vectors] for x in vectors]
    return add, mul


def _rook(m, finish):
    """Путь ладьи из (0,0) в (1,finish) по всем клеткам нечётной доски."""
    # Выход из строки совмещён со входом в следующую, вход и выход различны.
    stops = [i % 2 for i in range(m + 1)]
    if not finish:
        stops[-2:] = [2, 0]
    for i, row in enumerate([0, *range(2, m), 1]):
        start, end = stops[i : i + 2]
        yield row, start
        for col in range(m):
            if col not in (start, end):
                yield row, col
        yield row, end


def _paths(q, p, degree, add, neg):
    """Два гамильтоновых пути с общими концами и обязательные разности половин.

    При q=p берём шаги ±1,...,±r для первой половины, r=(p−1)/4.
    Их суммы покрывают все расстояния до 2r. В дополнительной половине
    разности шагов r+1,...,2r покрывают 1,...,r−1, а −r=(r+1)+2r.
    Путь второй половины использует шаги ±2r и ±(2r−1).

    При чётной степени q=m². В первой половине берём горизонтали и
    вертикали, во второй диагонали двух направлений. Обе содержат
    ладейный граф, значит их диаметры не больше двух. Переход между
    системами координат имеет вид ((a+b)/2,(a−b)/2).

    В оставшемся случае p≡1 (mod 4). Между классами по первой координате
    строим те же два циркулянта с полными двудольными блоками. В одном
    классе любая пара имеет общего соседа вне класса. В каждой половине
    обходим классы по циклу, удваивая в первом обходе каждую соседнюю
    пару ненулевых классов. Это позволяет закончить там же, где начали.
    """
    r = (p - 1) // 4
    if degree % 2 == 0:
        m = isqrt(q)
        half = [0] * m
        for x in range(m):
            half[add[x][x]] = x
        first = [x + m * y for x, y in _rook(m, 0)]
        second = [half[add[x][y]] + m * half[add[x][neg[y]]] for x, y in _rook(m, 1)]
        keep = {u for i in range(1, m) for u in (i, i * m)}
        omit = {u for i in range(1, m) for u in (i + i * m, i + neg[i] * m)}
        return first, second, keep, omit
    keep = {i for i in range(q) if 1 <= i % p <= r or p - r <= i % p}
    omit = {i for i in range(q) if r < i % p < p - r}
    if degree == 1:
        sequence = [4 * i + j for i in range(r) for j in (0, 1)]
        sequence.append(4 * r)
        sequence.extend(4 * i + j for i in reversed(range(r)) for j in (3, 2))
        return list(range(q)), [2 * r * x % p for x in sequence], keep, omit

    def path(step):
        """Обходит по q/p вершин из каждого класса, начиная и кончая нулевым."""
        visits = [0] * p
        indices = [0]
        for i in range(1, p, 2):
            indices.extend((i, i + 1, i, i + 1))
        indices.extend(list(range(p)) * (q // p - 2))
        indices.append(0)
        for i in indices:
            x = i * step % p
            yield x + p * visits[x]
            visits[x] += 1

    return list(path(1)), list(path(2 * r)), keep, omit


def _projective(n, w, t):
    """Второе семейство при W=q+1, q=2^a, t≡3 (mod 4), N=2(q−1)t.

    Заменяем аддитивную группу поля в основной конструкции на F_q*.
    Слои — точки проективной прямой. Для i≠j переход из плюса i
    в минус j умножает координату на i−j (на 1 при бесконечности)
    и не меняет номер по модулю t. Отношения множителей двух строк
    пробегают все ненулевые элементы на остальных столбцах, поскольку
    (i−x)/(j−x) задаёт биекцию прямой, удалены нуль и бесконечность.
    Для строк с бесконечностью остаётся линейная функция или её обратная.
    Это частный случай классических BGW(q+1,q,q−1), см.
    https://doi.org/10.1006/ffta.1999.0252 .

    Внутренние переходы плюс–минус используют всю F_q* при сдвигах
    второй координаты от 1 до h=(t−1)/2. Степень (N/2−1)/2+(q−1)h=K.
    Для разных слоёв отношения множителей дают общего соседа двум
    вершинам одного знака при совпадении последних координат. Иначе
    один из двух нужных сдвигов входит в 1,...,h, и общего соседа
    можно взять в одном из этих слоёв. Разные знаки в одном слое
    соединяются через любой переход со сдвигом 1, в разных слоях
    через межслойный переход. Недостающую поправку в F_q*×Z_t даёт
    хотя бы одна из половин, поскольку их множества шагов дополнительны.
    В одном слое и одной половине разности внутренних переходов покрывают
    все сдвиги кроме ±h. При t≥7 эти два сдвига в плюсе даём целиком,
    а в минусе покрываем суммой двух одинаковых сдвигов ±h/2 по модулю t.
    Такое распределение возможно, так как ±h и ±h/2 не пересекаются
    и обе половины вмещают 2(q−1) шагов. Остальные распределяем
    обратными парами. При t=3 в плюсе сдвиг +1 имеет больше половины множителей, произведения
    двух покрывают все множители при сдвиге −1. В минусе все нетривиальные
    множители при сдвиге 0 и хотя бы один при +1. Для −1 всё симметрично.
    """
    q, r, size = w - 1, w - 2, n // 2
    _, mul = _field(q, 2, q.bit_length() - 1)
    inv = [0] + [row.index(1) for row in mul[1:]]
    half = t // 2
    if t == 3:
        cut = (3 * r - 1) // 4
        keep = {(1, x) for x in range(1, cut + 1)}
        keep.update((2, inv[x]) for x in range(1, cut + 1))
        # Три K_{r,r} на плюсах z и минусах z+1. Размыкаем по одному
        # ребру в первом и последнем циклах и два во втором. Стыкуем
        # плюсы множителем 1, минусы множителем cut+1 при сдвиге +1.
        cycles = []
        factor = 1
        for z in range(3):
            row = []
            for x in range(1, q):
                row.extend((z * r + x - 1, size + ((z + 1) % 3) * r + mul[factor][x] - 1))
            cycles.append(row)
            factor = mul[factor][cut + 1]
        a, b, c = cycles
        order = a[:1] + a[:0:-1] + b[1:3] + c[2::-1] + c[:2:-1] + b[3:] + b[:1]
    else:
        reserved = (half + t) // 2
        keep = {(z, x) for z in (half, -half % t) for x in range(1, q)}
        for i in range(1, size):
            if len(keep) == (size - 1) // 2:
                break
            z, x = divmod(i, r)
            if z not in (reserved, -reserved % t):
                keep.update(((z, x + 1), (-z % t, inv[x + 1])))
        # Шаг из плюса имеет сдвиг +2, обратный сдвиг −2 либо −1.
        order = [x for i in range(size) for x in (i, size + (i + 2 * r) % size)]

    def adjacent(u, v):
        """Разность в прямом произведении Z_t и мультипликативной группы."""
        if u > v:
            u, v = v, u
        offset = (v // r - u // r) % t
        if u < size <= v:
            return 1 <= offset <= half
        ratio = mul[v % r + 1][inv[u % r + 1]]
        return ((offset, ratio) in keep) == (u < size)

    h = tuple(
        (i, j) for i, j in combinations(range(n), 2) if 1 < j - i < n - 1 and adjacent(order[i], order[j])
    )
    pos = [0] * n
    for i, x in enumerate(order):
        pos[x] = i
    edges = []
    for i, j in combinations(range(w), 2):
        multiplier = 1 if j == q else i ^ j
        for x in range(size):
            y = size + x - x % r + mul[multiplier][x % r + 1] - 1
            edges.append((i * n + pos[x], j * n + pos[y]))
            edges.append((i * n + pos[y], j * n + pos[x]))
    return h, tuple(sorted(edges))


def candidate(n, k, w):
    """Строит основание и переходы при L=W−1 для семейств над полями.

    Случай W=q+1 при q=2^a разобран в _projective.
    Далее W=q нечётная простая степень.

    Пусть N=2qt, qt≡1 (mod 4), t нечётно. В слое две половины с индексами
    из G=F_q×Z_t. Внутренние графы половин — дополнительные графы Кэли
    степени (qt−1)/2. Из +x слоя i в минус слоя j ведёт ребро со сдвигом
    (ij−j²,0), включая нулевой сдвиг при i=j. Внутри слоя добавляем
    из плюса в минус все сдвиги с последней координатой 1,...,(t−1)/2.
    Степень в слое (qt−1)/2+1+q(t−1)/2=K.

    Для двух плюсов из разных слоёв с одинаковой последней координатой
    общий сосед есть в слое j, поскольку разности сдвигов (i−i')j
    пробегают поле. Для двух минусов аналогично по столбцам. Разные
    последние координаты позволяют выбрать дополнительный сдвиг в одном
    из двух слоёв. При t>1 разности внутренних сдвигов дают всю G,
    при t=1 расстояния внутри половин проверены в _paths. Между разными
    знаками достаточно базового перехода с поправкой внутри одной из
    половин благодаря дополнительности их наборов разностей.

    Для t=1 используем два пути с одними концами, соединяя их двумя
    нулевыми переходами. При t>1 чередуем +x,−x, уменьшая последнюю
    координату на единицу после каждой пары. Оба диаметра равны двум.

    При t=1 используется инцидентность биаффинной плоскости, см.
    Hafner (2004), https://doi.org/10.1016/j.jctb.2003.07.002 .
    """
    if n % 8 == 0:
        from . import even_lift

        return even_lift.candidate(n, k, w)
    if w < 5 or w % 2 == 0 or n != 2 * k + w - 1 or n % 8 != 2 or k < 3:
        return None
    t, size = n // (2 * w), n // 2
    params = _prime_power(w)
    if n % (2 * w) or params is None:
        t, rest = divmod(n, 2 * (w - 2))
        if not rest and t % 4 == 3 and ((w - 1) & (w - 2)) == 0:
            return _projective(n, w, t)
        return None
    if t < 1 or (t == 1 and w == 5):
        return None
    p, degree = params
    add, mul = _field(w, p, degree)
    neg = [row.index(0) for row in add]
    if t == 1:
        first, second, keep, omit = _paths(w, p, degree, add, neg)
        order = first + [size + i for i in reversed(second)]
    else:
        keep, omit = set(), set()
        order = [sign + w * (-i % t) + i // t for i in range(size) for sign in (0, size)]
    for i in range(1, size):
        if len(keep) == (size - 1) // 2:
            break
        if i not in omit:
            keep.update((i, w * (-(i // w) % t) + neg[i % w]))

    def adjacent(u, v):
        """Проверяет ребро основания до перенумерации по циклу."""
        if u > v:
            u, v = v, u
        if u < size <= v:
            return u == v - size or 1 <= (v // w - u // w) % t <= t // 2
        diff = w * ((v // w - u // w) % t) + add[v % w][neg[u % w]]
        return (diff in keep) == (u < size)

    h = tuple(
        (i, j) for i, j in combinations(range(n), 2) if 1 < j - i < n - 1 and adjacent(order[i], order[j])
    )
    pos = [0] * n
    for i, x in enumerate(order):
        pos[x] = i
    edges = []
    for i, j in combinations(range(w), 2):
        f = add[mul[i][j]][neg[mul[j][j]]]
        g = add[mul[i][j]][neg[mul[i][i]]]
        for x in range(size):
            base = x - x % w + size
            edges.append((i * n + pos[x], j * n + pos[base + add[x % w][f]]))
            edges.append((i * n + pos[base + add[x % w][g]], j * n + pos[x]))
    return h, tuple(sorted(edges))


def _odd_traces(adj, count):
    """Точные следы Y⁵,Y⁷,...,Y^(2·count+1) за вычетом константы.

    Строка матрицы хранится одним целым числом. Отводим каждой записи
    достаточно бит для суммы всей строки последней степени (2K+1)^(2·count+1).
    Все слагаемые неотрицательны, перенос в следующую запись невозможен.
    """
    base = 2 * len(adj[0]) + 1
    width = (base ** (2 * count + 1)).bit_length()
    mask = (1 << width) - 1
    rows = [1 << (i * width) for i in range(len(adj))]
    for power in range(1, 2 * count + 2):
        rows = [rows[i] + 2 * sum(rows[j] for j in row) for i, row in enumerate(adj)]
        if power >= 5 and power % 2:
            yield sum((row >> (i * width)) & mask for i, row in enumerate(rows)) - base**power


def _unbalanced(traces, periods, n):
    """Восстанавливает разности кратностей α_d по нечётным следам.

    Для M_j=tr Y^(2j+1)−(2K+1)^(2j+1) имеем M_j=Σ α_d d (d²)^j.
    При m разрешённых d первые m значений задают все α_d. Применяя к
    коэффициентам полинома ∏_{u≠d}(X−u²) линейное отображение X^j→M_j,
    получаем α_d d ∏_{u≠d}(d²−u²). Дополнительные следы проверяют равенство.
    """
    if len(traces) < len(periods):
        return False
    alpha = {}
    for d, period in periods.items():
        coefficients = [1]
        divisor = d
        for u in periods:
            if u != d:
                coefficients.append(0)
                for i in reversed(range(len(coefficients))):
                    coefficients[i] = (coefficients[i - 1] if i else 0) - u * u * coefficients[i]
                divisor *= d * d - u * u
        value = sum(a * b for a, b in zip(coefficients, traces))
        multiplicity, remainder = divmod(value, divisor)
        if remainder or multiplicity % period:
            return True
        alpha[d] = multiplicity
    if sum(map(abs, alpha.values())) > n - 1:
        return True
    for j in range(len(periods), len(traces)):
        if traces[j] != sum(a * d ** (2 * j + 1) for d, a in alpha.items()):
            return True
    return False


def fixed_impossible(adj, w):
    """Проверяет дополнительные запреты для заданного H при нечётном W≥5.

    Каждое P_ij коммутирует с C, поэтому сохраняет гистограмму строки C.
    Совместим два слоя по их паросочетанию. Все W−2 переходов через третий
    слой также сохраняют гистограммы как композиции таких перестановок.
    Их объединение B — простой (W−2)-регулярный граф внутри каждого класса.
    Значит, размер класса не меньше W−1 и чётен по лемме о рукопожатиях.
    Когда W−1 есть степень двойки, единственное разложение rs=W−1
    с нечётным s−r даёт d=W−2 и α_d=1. В этом случае B двудолен,
    так что в классе хотя бы 2(W−2) вершин.

    Разобьём неупорядоченные пары различных вершин по значению C_uv
    и классам обоих концов. Паросочетание между слоями сохраняет это
    разбиение. Внутри каждой части числа рёбер H и H' равны. Остаток
    (число пар минус удвоенное число рёбер H) равен числу рёбер B,
    он неотрицателен, а для разных классов концов равен нулю.

    Далее считаем треугольники через общих соседей и применяем точные
    следы Y. Для N>192 ограничиваемся первой и третьей степенями. Это
    сокращает объём вычислений и может только ослабить проверку.
    """
    n = len(adj)
    if w < 5 or w % 2 == 0 or not n:
        return False
    k = len(adj[0])
    if k < 3 or n != 2 * k + w - 1:
        return False
    bits = [sum(1 << v for v in row) for row in adj]
    profiles = {}
    classes = []
    remaining = [0] * (k + 1)
    trace3 = 0
    for i, neighbors in enumerate(bits):
        counts = [0] * (k + 1)
        for j, mask in enumerate(bits):
            common = (neighbors & mask).bit_count()
            edge = (neighbors >> j) & 1
            if edge:
                trace3 += common
            counts[common + edge] += 1
            if i < j:
                remaining[common + edge] += 1 - 2 * edge
        if counts[0]:
            return True  # Внутри слоя остаётся пара на расстоянии больше двух.
        key = tuple(counts)
        classes.append(profiles.setdefault(key, len(profiles)))
    if min(remaining) < 0:
        return True
    minimum = 2 * (w - 2) if ((w - 1) & (w - 2)) == 0 else w - 1
    sizes = [0] * len(profiles)
    for group in classes:
        sizes[group] += 1
    if any(size < minimum or size % 2 for size in sizes):
        return True
    if len(profiles) > 1:
        balance = {}
        for i, j in combinations(range(n), 2):
            edge = (bits[i] >> j) & 1
            a, b = classes[i], classes[j]
            pair = (min(a, b), max(a, b), (bits[i] & bits[j]).bit_count() + edge)
            balance[pair] = balance.get(pair, 0) + 1 - 2 * edge
        if any(value < 0 or (a != b and value) for (a, b, _), value in balance.items()):
            return True

    periods = {}
    for r in range(1, isqrt(w - 1) + 1):
        s, rem = divmod(w - 1, r)
        d, e = s - r, s + r
        if not rem and d % 2 and d < 2 * k:
            periods[d] = e // gcd(e, w * d)
    traces = [w - 2, n * (12 * k + 1) + 8 * trace3 - (2 * k + 1) ** 3]
    if _unbalanced(traces, periods, n):
        return True
    if n > 192:
        return False
    traces.extend(_odd_traces(adj, max(2, len(periods))))
    return _unbalanced(traces, periods, n)
