"""Два слоя с рёбрами, заданными суммами номеров по модулю N.

Пусть B — разрешённые суммы концов в каждом слое, J — сдвиги переходов
из первого слоя во второй. Для диаметра два достаточно B−B=Z_N и
B+(J∪(−J))=Z_N. Действительно, x−y=b−b' даёт общего соседа b−x=b'−y,
а x+y=b±j даёт внутренний шаг до перехода либо после него. Если так
потребовалась петля, достаточно одного ребра. Удаление петель снимает
по единице степени у вершин с 2x∈B. Их соединяем паросочетанием
из ранее свободных рёбер. Поскольку K<N−1, оба диаметра оптимальны.
"""


def build(n, sums, repairs, order, shifts):
    """Перенумеровывает рёбра по гамильтонову циклу, заменив петли паросочетанием."""
    pos = [0] * n
    for i, x in enumerate(order):
        pos[x] = i
    chords = []
    for i, x in enumerate(order):
        for total in sums:
            j = pos[(total - x) % n]
            if 1 < j - i < n - 1:
                chords.append((i, j))
    for x, y in repairs:
        i, j = sorted((pos[x], pos[y]))
        if 1 < j - i < n - 1:
            chords.append((i, j))
    edges = tuple((i, n + pos[(x + shift) % n]) for i, x in enumerate(order) for shift in shifts)
    return tuple(sorted(chords)), edges


def _width(n, k, l):
    """Ищет 2≤d≤L с 2d<M, K≥2⌈M/(2d)⌉+d−[M≡1 (mod 2d)]."""
    if n % 2 or not 3 <= k < n // 2 or not 2 <= l <= n:
        return None
    m = n // 2
    for width in range(2, min(l, (m - 1) // 2) + 1):
        q, r = divmod(m - 1, 2 * width)
        if 2 * (q + 1) + width - int(r == 0) <= k:
            return width
    return None


def applies(n, k, l):
    """Проверяет условия без построения рёбер."""
    return _width(n, k, l) is not None


def even(n, k, l):
    """Строит два слоя чётного порядка N=2M, K<M.

    Положим p=2d, q=⌈M/p⌉≥2, r=M−(q−1)p, c=−⌈r/2⌉. В Z_M берём
    E={0,p,...,(q−1)p}, I=[c,c+d], O=E∪I. Они пересекаются в 0 и,
    лишь при r=1, в −1. Поэтому для B=2E∪(2O+1) выполняется
    |B|=2q+d−[r=1]. Сдвиги J={1,3,...,2d−1} с обоими знаками образуют
    2d последовательных нечётных чисел. Вдоль каждой чётности расстояния
    между соседями в B не больше 2p, откуда B+(J∪(−J))=Z_N.

    Для B−B достаточно показать, что объединение I−E и E−I−δ равно Z_M
    при δ=0,1. Первый случай даёт чётные разности между нечётными суммами,
    второй — нечётные разности между различными чётностями. Эти два
    множества состоят из интервалов длины d+1. На прямой начала первых
    интервалов равны x₀=c, x_j=c+r+(j−1)p при 1≤j≤q, причём x_q=c+M.
    У вторых начала y_j=jp−c−d−δ при 0≤j<q. Разность y_j−x_j равна
    D=d+(r mod 2)−δ для j>0 и D−p+r для j=0. Поэтому y_j−x_j≤d+1
    и x_{j+1}−y_j=p−D≤d+1. Пропущенных позиций нет.

    Петли возникают в E и E+M. В каждом списке соединяем соседей попарно,
    сумма чётна и её половина по модулю M лежит строго между соседями E.
    Если q=2a+1, оставшиеся концы соединяем друг с другом. Их сумма
    M−2r по модулю N свободна, поскольку ⌊(M−2r)/2⌋=ap−⌈r/2⌉ вне E и I
    при a≥1. Её оставляем свободной при доборе любых нечётных сумм до K.
    Две суммы 2c+1 и 2c+3 дают гамильтонов цикл, так как два отражения
    подряд переводят чётную вершину в следующую чётную. Добавляем до L
    произвольные новые сдвиги, каждый задаёт совершенное паросочетание.
    """
    width = _width(n, k, l)
    if width is None:
        return None
    m = n // 2
    p = 2 * width
    e = list(range(0, m, p))
    r = m - e[-1]
    c = -((r + 1) // 2)
    odd = set(e) | {(c + j) % m for j in range(width + 1)}
    sums = {2 * x for x in e} | {2 * x + 1 for x in odd}
    repairs = [(a + d, b + d) for a, b in zip(e[::2], e[1::2]) for d in (0, m)]
    blocked = None
    if len(e) % 2:
        repairs.append((e[-1], e[-1] + m))
        blocked = (2 * e[-1] + m) % n
    for a in range(1, n, 2):
        if len(sums) == k:
            break
        if a != blocked:
            sums.add(a)
    order = [x for i in range(m) for x in (2 * i, (2 * c + 1 - 2 * i) % n)]
    shifts = list(range(1, 2 * width, 2))
    shifts.extend(x for x in range(n) if x % 2 == 0 or x >= 2 * width)
    return build(n, sums, repairs, order, shifts[:l])
