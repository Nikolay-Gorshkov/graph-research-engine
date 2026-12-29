"""Два одинаковых колеса диаметра два с L≥2 переходами на вершину.

Сначала проверяем возможность построить граф сумм, см. _sums и prism_sums.even.
Если прежние конструкции не подходят, используем также отражения из
prism_sums.candidate или двойное накрытие из prism_cover.candidate.
В остальных конструкциях S содержит 0 и все ориентированные шаги
в колесе на Z_N. Для переходов
x → tx + j при j ∈ J достаточны равенства S+S = Z_N и (S ∪ tS)+J = Z_N.
Первое даёт пути внутри слоя. Второе означает, что от x до любой вершины
другого слоя хватит перехода и одного шага до него или после. Для t=L,
J=[0,L−1] квоты верны без ограничения на НОД, так как Lx+j перечисляют
целые от 0 до NL−1 ровно один раз. В каждой конструкции ±1 входят в S,
а N>2K+1 исключает полноту основания. Оба диаметра оптимальны.

В частности, покрыты все N=2K+2. Для K=2m+1 достаточно r=m и антипода,
для K=2m берём r=m−1 и один дальний шаг. В обоих случаях две нечётные
дуги ниже имеют длину не больше 3r+2, при L>2 можно добавить переходы.
В общем случае неудача подбора не даёт нижней оценки.
"""

from math import gcd, isqrt

from . import prism_cover, prism_sums


def _intervals(n, k, l):
    """Покрывает шагами радиуса r и несколькими удалёнными центрами.

    При K=2m+ε, r=m−s и b=2r+1 выбираем наименьшее s≥0, для которого
    N≤(2s+2+ε)b−1. Суммы двух малых шагов дают [−2r,2r], затем каждый из
    s центров r+ib добавляет справа b последовательных позиций. Последний
    центр можно сдвинуть к началу до ⌊(N−1)/2⌋. Предыдущий строго меньше
    этой позиции по минимальности s. При ε=1 антипод покрывает ещё по r
    позиций с обеих сторон. Итого S+S покрывает весь цикл.

    Для L=2 берём t=2 и J={0,a}. На дуге между сдвигами длины d≤2r+1
    достаточно малых шагов. Если d нечётно и d≤3r+2, то любая внутренняя
    точка дальше r от обоих концов находится на чётном расстоянии ≤2r
    от одного из них, а это удвоенный малый шаг. Для чётного N обе дуги
    выбираем нечётными, и две строки 2x, 2x+a дают ровно две связи
    на каждый номер. Для нечётного N умножение на два обратимо.
    """
    m, odd = divmod(k, 2)
    for s in range(m):
        r = m - s
        b = 2 * r + 1
        if n <= (2 * s + 2 + odd) * b - 1:
            break
    else:
        return None
    if n <= l * b:
        t, shifts = l, range(l)
    else:
        a = 2 * r if n % 2 else (n // 2 - 1) | 1
        # При N=11, K=4 имеем S={0,±1,±4}, S∪2S={−4,…,4}, a=2.
        if n - a > 3 * r + 2 and (n, k) != (11, 4):
            return None
        t, shifts = 2, (0, a)
    steps = list(range(1, r + 1))
    steps.extend(min(r + i * b, (n - 1) // 2) for i in range(1, s + 1))
    return steps, t, shifts


def _multiples(n, k, l):
    """Покрывает кратные L на интервале [−Lq,Lq], q=⌈(N−L)/(2L)⌉.

    Добавляем шаги от p+1 до q, где p=⌊q/L⌋. Для p/L<j≤p имеем
    p<Lj≤q. Рекурсия q ← ⌊q/L²⌋ гарантирует, что для любого 1≤j≤q
    присутствует j или Lj. Поэтому S ∪ LS содержит нужные кратные, а
    последующие сдвиги от 0 до L−1 покрывают N позиций.

    Разности верхнего интервала дают [0,q−p−1], шаг 1 вместе с p+1
    закрывает возможный пропуск p, а суммы дают [2p+2,2q]. Единственный
    возможный пропуск q+1 заполняет сумма q и 1. Для расширения [0,2q]
    каждый следующий центр c=q+i(q−p) добавляет интервал [c+p+1,c+q].
    При фиксированном L достаточно степени N/(L+1)+O(log N), поскольку
    суммарная длина верхних интервалов qL/(L+1)+O(log N), а число центров
    ограничено константой, зависящей от L. Лишняя степень заполняется
    произвольными парами противоположных шагов и при необходимости антиподом.
    """
    q = (n + l - 1) // (2 * l)
    if not q:
        return None
    width = q - q // l
    count = max(0, (n // 2 - 2 * q + width - 1) // width)
    if width + count > k // 2:
        return None
    steps = {1}
    top = q
    while top:
        steps.update(range(top // l + 1, top + 1))
        top //= l * l
    steps.update(q + i * width for i in range(1, count + 1))
    return _fill(steps, k, l, range(l))


def _fill(steps, k, t, shifts):
    """Добирает недостающую степень, антипод при нечётном K добавит candidate."""
    if len(steps) > k // 2:
        return None
    for v in range(2, k // 2 + 1):
        if len(steps) == k // 2:
            break
        steps.add(v)
    return sorted(steps), t, shifts


def _width(n, k, l):
    """Подбирает ширину для нечётного порядка без построения рёбер."""
    if n % 2 == 0:
        return 0
    m = (n - 1) // 2
    d = min(l, isqrt(m + 1))
    return d if d - 1 + (m + d) // d <= k else 0


def _sums(n, k, l, d):
    """Все нечётные N=2m+1 при чётной K≥d−1+⌈(m+1)/d⌉, 2≤d≤L.

    Выберем A⊂[0,m] из K точек. Включим [0,d−1], затем добавляем
    через d до m, включая m даже при неполном шаге. Для этого нужны
    d+⌈(m−d+1)/d⌉ точек. При d=min(L,⌊√(m+1)⌋) их число при фиксированном
    L равно N/(2L)+O(L), а необходимо N≤L(2K+1) по числу внешних целей.
    Любое дополнение до K сохраняет максимальный промежуток d.

    Внутренние рёбра зададим суммами концов из B=2A. Разности A−A
    заполняют [−m,m], поскольку интервалы a−[0,d−1] стыкуются. Двойка
    обратима по модулю N, поэтому B−B покрывает все разности. Это даёт
    внутренние пути длины до двух. Для внешних переходов x → x+j
    берём J из L последовательных сдвигов начиная с δ=m+1. Суммы концов
    достижимых внешних пар содержат B+J и B−J в зависимости от порядка
    шагов. Первые d сдвигов и их отрицания смежны, так как −δ=δ−1.
    Получившийся интервал длины 2d закрывает все промежутки B на цикле.

    Удаление петель лишь укорачивает пути. По единице степени теряют
    ровно вершины A. Соединяем их попарно по возрастанию. Новые суммы
    не принадлежат B, так как середина между соседними точками не в A,
    а сумма меньше N. Отражения с суммами 0 и 2 дают гамильтонов путь
    0,2,−2,4,−4,…,2m,−2m=1. Добавленная пара 0,1 замыкает его.
    """
    m = n // 2
    points = set(range(d)) | set(range(d - 1, m, d)) | {m}
    for v in range(d, k):
        if len(points) == k:
            break
        points.add(v)
    order = [0]
    for v in range(2, n, 2):
        order.extend((v, n - v))
    points = sorted(points)
    repairs = [(points[i], points[i + 1]) for i in range(0, k, 2)]
    shifts = [(m + 1 + j) % n for j in range(l)]
    return prism_sums.build(n, {2 * a for a in points}, repairs, order, shifts)


def _valid(n, k, l):
    return k >= 3 and n > 2 * k + 1 and n * k % 2 == 0 and 2 <= l <= n


def _differences(n, k, l):
    """Ищет шаги по разностям, при необходимости с меньшей внешней степенью."""
    if plan := _intervals(n, k, l):
        return plan
    for t in range(l, 1, -1):
        if plan := _multiples(n, k, t):
            return plan
    return None


def _edges(n, l, t, shifts):
    """Достраивает переходы до любой большей степени, сохраняя диаметр.

    Пусть g=НОД(t,N). В каждом блоке из N/g последовательных x значения
    tx перечисляют все кратные g по модулю N. Неиспользованные сдвиги
    поровну распределены по классам вычетов по g. Чередуем их в этом
    порядке. Для дополнительного ребра с номером j и блока с номером b
    берём сдвиг с индексом j+b в циклическом списке. Каждый j даёт
    биекцию, так как g блоков попадают в разные классы. Для каждого
    фиксированного x сдвиги различны до исчерпания всех N соседей.
    """
    if l == len(shifts):
        return tuple((i, n + (t * i + j) % n) for i in range(n) for j in shifts)
    g = gcd(t, n)
    spare = [[] for _ in range(g)]
    used = set(shifts)
    for j in range(n):
        if j not in used:
            spare[j % g].append(j)
    cycle = [j for group in zip(*spare, strict=True) for j in group]
    offsets = [(*shifts, *(cycle[(i + b) % len(cycle)] for i in range(l - len(shifts)))) for b in range(g)]
    return tuple((i, n + (t * i + j) % n) for i in range(n) for j in offsets[i // (n // g)])


def applies(n, k, w, l):
    """Сохраняет неявный каталог для внешней степени N−1."""
    if w != 2 or l == n - 1 or not _valid(n, k, l):
        return False
    return (
        _width(n, k, l) > 0
        or prism_sums.applies(n, k, l)
        or prism_cover.applies(n, k, l)
        or _differences(n, k, l) is not None
    )


def candidate(n, k, l):
    """Возвращает хорды одного основания и связи двух слоёв в сквозной нумерации."""
    if not _valid(n, k, l):
        return None
    if d := _width(n, k, l):
        return _sums(n, k, l, d)
    if previous := prism_sums.even(n, k, l):
        return previous
    plan = _differences(n, k, l)
    if plan is None:
        if prism_cover.applies(n, k, l):
            return prism_cover.candidate(n, k, l)
        return prism_sums.candidate(n, k, l)
    steps, t, shifts = plan
    chords = []
    for step in steps:
        if step != 1:
            chords.extend((i, i + step) for i in range(n - step))
            chords.extend((i, i + n - step) for i in range(step))
    if k % 2:
        chords.extend((i, i + n // 2) for i in range(n // 2))
    return tuple(chords), _edges(n, l, t, shifts)
