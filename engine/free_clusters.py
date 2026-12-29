"""Группы клик с диаметром не больше трёх.

Пусть t чётно, g=t/2+1, r=K+1−t≥3, t≥r+1. Берём H=2rg клик, каждая размера t. Сократим Δ=Ht−N из
них на одну вершину, 0≤Δ≤H. Положим h=t−r−1. Если Δ=1, требуем h=0. В коде t=2⌊(K+1)/3⌋,
поскольку Ht=r t(t+2) и такое t близко к максимуму.

Клики нумеруем (a,b)∈Z_g×Z_{2r}, группы образуют клики с общим a. В каждой клике вершины (c,i),
c≠a, i=0,1. Ориентируем каждую пару групп, по кругу выбирая более короткое направление, при
равенстве от меньшего номера к большему. Для a→c проводим ровно одно ребро между кликами (a,b) и
(c,d). Концы (c,i) и (a,i), где i=0, если d−b∈S={0,…,r−2,r}, и i=1 иначе. В обеих частях
разбиения Z_{2r} ровно r элементов и разности каждой покрывают всю группу. Действительно, S даёт
расстояния 1,…,r−2 и 2,…,r, а другая часть есть r−1 и отрезок r+1,…,2r−1. Поэтому каждая вершина
имеет r внешних соседей. Более того, любые две одноимённые вершины разных клик одной группы
имеют общего соседа во встречной группе.

В каждой сокращаемой клике группы a удаляем (a+1,1). Её r внешних рёбер переподключаем к r
различным оставшимся вершинам этой клики, так как t−1≥r. У двух концов одного ребра
одновременного удаления быть не может, поскольку g≥3. Между кликами разных групп по-прежнему
одно ребро, значит расстояния между их вершинами ≤3.

Для оставшейся пары x,y из разных клик одной группы a рассмотрим сначала x с именем
(c,i)≠(a−1,1). До удаления у x был общий сосед z с одноимённой вершиной x' в клике y. У z имя
(a,i) в группе c. Она не могла быть удалена по выбору x. Поэтому x по-прежнему достигает клики y
через z за два шага, даже если ребро zx' сменило конец в этой клике. До y нужен ещё максимум
один шаг. То же рассуждение симметрично от y. Остался случай, когда оба имеют имя (a−1,1). Их
общий сосед мог быть удалён, но оба новых конца лежат в одной клике, значит путь с одним
дополнительным шагом всё равно есть.

В каждой сокращённой клике остаются h вершин с дефицитом один, их выбор свободен. При чётном h>0
располагаем Δ сокращённых клик по кругу. Из каждой назначаем h/2 таких вершин для связи со
следующей, h/2 для связи с предыдущей. Если h нечётно, то Δ чётно по чётности NK (t чётно),
соединяем соседние пары клик, все h концов идут в парную клику. Чтобы новое ребро не повторяло
уже имеющееся, при выборе всех h дефицитов исключаем старый конец ребра в следующую (либо
парную) клику, если он ещё существует. Если он удалён, новый конец сам не имеет дефицита. Это
возможно, поскольку h<t−1. Стыкуем половины или пары биекциями. При Δ=2 и чётном h половины не
пересекаются.

Гамильтонов цикл проходит клики в порядке возрастания b, для каждого b проходя a=0,…,g−1. При
переходе между кликами разность вторых координат равна 0 либо 1, значит используются только
вершины с i=0. Вход и выход различны, поскольку предыдущая и следующая группы различны. Внутри
клики обходим оставшиеся вершины в любом порядке. Это даёт нужную циклическую нумерацию. Для
равенства D=3 отдельно достаточно N>K²+1 по Муру.
"""


def cluster_plan(n, k):
    t = 2 * ((k + 1) // 3)
    r = k + 1 - t
    if r < 3 or t < r + 1 or n * k % 2:
        return
    g = t // 2 + 1
    count = 2 * r * g
    delta = t * count - n
    if 0 <= delta <= count and not (delta == 1 and t > r + 1):
        return r, t, g, delta


def cluster_chords(n, k):
    plan = cluster_plan(n, k)
    if plan is None:
        return
    r, t, g, delta = plan
    s = 2 * r
    groups = [(a, b) for b in range(s) for a in range(g)]
    shortened = groups[:delta]
    # Обе части дают все разности по модулю 2r.
    basis = set(range(r - 1)) | {r}

    # Фиксированная ориентация каждой пары групп.
    def port(x, y):
        a, b = x
        c, d = y
        forward = (c - a) % g < (a - c) % g or ((c - a) % g == (a - c) % g and a < c)
        return c, int((d - b if forward else b - d) % s not in basis)

    slots = {x: [(c, i) for c in range(g) if c != x[0] for i in range(2)] for x in groups}
    chosen = {}
    stubs = {}
    for i, x in enumerate(shortened):
        dead = ((x[0] + 1) % g, 1)
        slots[x].remove(dead)
        targets = [y for y in groups if y[0] != x[0] and port(x, y) == dead]
        assert len(targets) == r
        missing = t - r - 1
        if missing:
            y = shortened[(i ^ 1) if missing % 2 else (i + 1) % delta]
            blocked = port(x, y) if y[0] != x[0] else None
            stubs[x] = [u for u in slots[x] if u != blocked][:missing]
        else:
            stubs[x] = []
        for y, u in zip(targets, [u for u in slots[x] if u not in stubs[x]], strict=True):
            chosen[x, y] = u

    def endpoint(x, y):
        return chosen.get((x, y), port(x, y))

    pos = {}
    edges = []
    start = 0
    for i, x in enumerate(groups):
        first = endpoint(x, groups[i - 1])
        last = endpoint(x, groups[(i + 1) % len(groups)])
        order = [first] + [u for u in slots[x] if u not in (first, last)] + [last]
        for j, u in enumerate(order):
            pos[x, u] = start + j
            edges.extend((start + h, start + j) for h in range(j))
        start += len(order)
    for i, x in enumerate(groups):
        for y in groups[:i]:
            if x[0] != y[0]:
                edges.append((pos[x, endpoint(x, y)], pos[y, endpoint(y, x)]))
    for i, x in enumerate(shortened):
        h = len(stubs[x])
        if h % 2:
            if i % 2:
                continue
            y = shortened[i + 1]
            pairs = zip(stubs[x], stubs[y])
        else:
            y = shortened[(i + 1) % delta]
            pairs = zip(stubs[x][: h // 2], stubs[y][h // 2 :])
        edges.extend((pos[x, u], pos[y, v]) for u, v in pairs)
    return [(min(x, y), max(x, y)) for x, y in edges if 1 < abs(x - y) < n - 1]
