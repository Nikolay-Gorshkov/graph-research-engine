"""Воспроизводимый запрет D≤3 для трёх одинаковых кубических колёс на 12 вершинах.

Межслойные рёбра образуют паросочетание, по шесть на каждую пару
слоёв. Обозначим через U и V его концы в A и B, через X и Y оставшиеся
половины A и B. Из X в Y за три шага ведут лишь два вида пути.
Можно пройти через ребро U–V с внутренним шагом до и после него
или через одно внутреннее ребро третьего слоя C между двумя переходами.
Два перехода подряд немедленно возвращают в ту же вершину.

Поэтому каждый x в X имеет соседа в U, иначе доступно не более трёх y.
Если этот сосед u единственный, каждый вид пути должен дать по три цели.
Поэтому партнёры обеих вершин x и u изолированы каждый в своей
половине. Действительно, партнёр x в C смежен с тремя партнёрами
вершин Y, а партнёр u в B — с тремя вершинами Y. Отсюда признак
force применяется к обоим концам любого ребра разреза, на котором
хотя бы один конец имеет ровно одного соседа за разрезом.

Для i в U и x в X от x до партнёра i в V нужен ровно один переход.
Если в A от x до i больше двух шагов, переход обязан быть средним,
то есть один из соседей x в U имеет образ, смежный с образом i.
В частности, при изолированном в V образе i таких x нет.
Для двух вершин U на внутреннем расстоянии больше трёх единственный
способ сократить его до трёх проходит через смежные образы в V.
Вершины разных половин не могут сократить расстояние таким способом.

Каждое требование к образу i задаётся множеством вершин, хотя бы
с одним из образов которых он должен быть смежен. Если пересечение
этих множеств пусто, одного соседа недостаточно. Два соседа в своей
половине — максимум, так как хотя бы один находится за разрезом.
Поэтому число таких требований к степени два не выше числа вершин
степени два у партнёра. Число изолированных образов заключено между
числом вынужденных образов и числом вершин без требований смежности.

Перебираем все хорды с точностью до симметрий цикла. Для каждого колеса
удаляем разбиения без допустимого партнёра для одной из половин.
Наконец, число не покрытых путями через U–V пар X×Y не может превышать
максимального размера разреза в C среди оставшихся разбиений. Каждое
ребро этого разреза обслуживает единственную пару. Отбор использует
только необходимые условия, без предположений об оптимальности колеса.
"""

from functools import cache
from itertools import combinations, permutations
from time import monotonic

from .free_model import Spec

_V = frozenset(range(12))
_I = range(6)
_ALL = (1 << 12) - 1


def _wheels():
    """Каждый класс представлен лексикографически первым набором хорд.

    Его первая хорда (0,t) реализует наименьшее расстояние t вдоль цикла.
    Для сравнения достаточно поворотов и отражений, переводящих такую же
    короткую хорду в (0,t). У антипода допустимы обе ориентации.
    Вместо сортировки образа сравниваем партнёров по порядку вершин.
    В первой различающейся позиции партнёр в обоих наборах старше,
    иначе отличие обнаружилось бы у него. Поэтому порядки совпадают.
    """
    mate = [0] * 12
    for t in range(2, 7):
        mate[0], mate[t] = t, 0

        def extend(left, chords):
            if left:
                x = min(left)
                for y in left:
                    if t <= y - x <= 12 - t:
                        mate[x], mate[y] = y, x
                        yield from extend(left - {x, y}, chords + ((x, y),))
                return
            for x, y in chords:
                for start, end in ((x, y), (y, x)):
                    if (end - start) % 12 != t:
                        continue
                    for origin, sign in ((start, 1), (end, -1)):
                        if origin == 0 and sign == 1:
                            continue
                        for z in range(1, 12):
                            image = sign * (mate[(origin + sign * z) % 12] - origin) % 12
                            if image < mate[z]:
                                return
                            if image > mate[z]:
                                break
            yield chords

        yield from extend(_V - {0, t}, ((0, t),))


def _partitions():
    """В каждом числе один бит на разрез 6+6 с нулём в первой половине."""
    cuts = [frozenset((0, *rest)) for rest in combinations(range(1, 12), 5)]
    membership = [sum(1 << t for t, u in enumerate(cuts) if i in u) for i in range(12)]
    across = [[a ^ b for b in membership] for a in membership]
    masks = [sum(1 << i for i in cut) for cut in cuts]
    return cuts, across, (1 << len(cuts)) - 1, masks


@cache
def _bits(mask):
    return tuple(i for i in range(12) if (mask >> i) & 1)


def _profiles(chords, data=None):
    halves, across, all_cuts, masks = data or _partitions()
    g = [[(i - 1) % 12, (i + 1) % 12] for i in range(12)]
    for x, y in chords:
        g[x].append(y)
        g[y].append(x)
    # Здесь бит соответствует вершине. В шар радиуса два входят соседи i
    # и их соседи, в том числе i. Вне шара радиуса три остаются вершины,
    # далёкие и от i, и от каждого соседа i.
    neighbors = [(1 << a) | (1 << b) | (1 << c) for a, b, c in g]
    far = [
        _ALL ^ (neighbors[i] | neighbors[a] | neighbors[b] | neighbors[c]) for i, (a, b, c) in enumerate(g)
    ]
    distant = [far[i] & far[a] & far[b] & far[c] for i, (a, b, c) in enumerate(g)]

    # Для i и j единицы across[i][j] означают, что разрез их разделяет.
    candidates = all_cuts
    single, isolated = [], []
    for i, row in enumerate(g):
        a, b, c = row
        ai = across[i]
        a, b, c = ai[a], ai[b], ai[c]
        isolated.append(a & b & c)
        some = a | b | c
        single.append(some & ~(a & b | a & c | b & c))
        candidates &= some
        for j in _bits(distant[i]):
            candidates &= ~across[i][j]
    forced, vacant = [], []
    for i, row in enumerate(g):
        mask = single[i]
        for j in row:
            mask |= single[j] & across[i][j]
        forced.append(mask)
        free = 0 if distant[i] else candidates
        for j in _bits(far[i]):
            free &= ~across[i][j]
        vacant.append(free)
        candidates &= free | ~mask

    def profile(u, x, bit):
        index = {v: i for i, v in enumerate(sorted(u))}
        rows = []
        for i in index:
            inner = tuple(index[j] for j in g[i] if j in u)
            needs = tuple(tuple(index[k] for k in g[j] if k in u) for j in _bits(far[i]) if j in x)
            needs += tuple((index[j],) for j in _bits(distant[i]))
            rows.append((inner, needs, bool(forced[i] & bit)))
        return tuple(rows)

    # Три счётчика для каждой половины до перечисления конкретных образов.
    # Изолированные образы требуются всем вынужденным вершинам и возможны
    # только у вершин без требований смежности.
    def counters(u, bit):
        f = q = h = 0
        for i in u:
            f += bool(forced[i] & bit)
            q += bool(isolated[i] & bit)
            h += bool(vacant[i] & bit)
        return f, q, h

    first = {}
    while candidates:
        bit = candidates & -candidates
        candidates ^= bit
        u = halves[bit.bit_length() - 1]
        x = _V - u
        first[u] = (counters(u, bit), bit)
        first[x] = (counters(x, bit), bit)
    kinds = {keys for keys, _ in first.values()}
    surviving = {
        key
        for key in kinds
        if any(key[0] <= other[1] <= key[2] and other[0] <= key[1] <= other[2] for other in kinds)
    }

    # Если у образа i внутри половины только один сосед, прообраз этого
    # соседа должен удовлетворять всем требованиям в строке i.
    def limits(u, key, bit):
        mask = masks[bit.bit_length() - 1]
        if 0 not in u:
            mask ^= _ALL
        two = need_two = 0
        for i in u:
            two += bool(single[i] & bit)
            if vacant[i] & bit:
                continue
            allowed = mask
            if distant[i]:
                allowed = distant[i] if distant[i].bit_count() == 1 else 0
            for j in _bits(far[i] & ~mask):
                allowed &= neighbors[j]
            need_two += not allowed
        return (*key, two, need_two)

    caps = {}
    for u, (keys, bit) in first.items():
        x = _V - u
        if keys in surviving and first[x][0] in surviving:
            caps[u] = limits(u, keys, bit)
    sides = {(a, caps[_V - u]) for u, a in caps.items()}
    active = _active(sides)
    cuts = {u: profile(u, _V - u, first[u][1]) for u, a in caps.items() if (a, caps[_V - u]) in active}
    return g, cuts, caps


def _compatible(u, v):
    return u[0] <= v[1] <= u[2] and v[0] <= u[1] <= v[2] and u[3] >= v[4] and v[3] >= u[4]


def _active(sides):
    """Фильтр по циклу трёх разрезов, с повторами и обеими ориентациями."""

    # В каждой половине q изолированных и t вершин внутренней степени два.
    # Число рёбер разреза S = 3q + t + 2(6-q-t) = 12 + q - t.
    def size(a):
        return 12 + a[1] - a[3]

    # Через i–j идёт d_i d_j путей X–Y, где d — степень за разрезом.
    # Разложим d_i d_j = 2(d_i+d_j)-4 + (d_i-2)(d_j-2).
    # Каждая единица в d обязана соединиться с тройкой по условию force.
    # Это x+y различных пар с последним слагаемым −1. Вклад +1 возможен
    # только для двух троек, оставшихся после этих обязательных назначений.
    # Добавляем не более S(c) путей через третий слой. Нужно хотя бы 6·6.
    def enough(a, b, c):
        x, y = a[3], b[3]
        best = 2 * (size(a) + size(b)) - 24 - x - y + min(a[1] - y, b[1] - x)
        return best + size(c) >= 36

    # Половины (a,b), (c,d), (e,f) относятся к трём слоям, паросочетания
    # соединяют a–c, b–e, d–f. Проверяем каждую пару с её третьим слоем.
    active = set()
    for a, b in sides:
        for c, d in sides:
            if not _compatible(a, c):
                continue
            for e, f in sides:
                if (
                    _compatible(b, e)
                    and _compatible(d, f)
                    and enough(a, c, e)
                    and enough(b, e, c)
                    and enough(d, f, a)
                ):
                    active.add((a, b))
                    break
            if (a, b) in active:
                break
    return active


def _proof(deadline=None):
    if deadline is not None and monotonic() >= deadline:
        return 0, 0, False
    # Каждый бит отвечает одной из 6! биекций двух нумерованных половин.
    perms = list(permutations(_I))
    forward = [[sum(1 << t for t, p in enumerate(perms) if p[i] == j) for j in _I] for i in _I]
    # Обратная биекция переводит i в j тогда и только тогда, когда прямая j в i.
    maps = forward, list(zip(*forward))

    @cache
    def support(back, i, needs, force, rows):
        table = maps[back]
        choices = 0
        for j, neighbors in enumerate(rows):
            if (force and neighbors) or (needs and not neighbors):
                continue
            mask = table[i][j]
            for group in needs:
                some = 0
                for x in group:
                    for y in neighbors:
                        some |= table[x][y]
                mask &= some
            choices |= mask
        return choices

    @cache
    def possible(a, b):
        mask = (1 << len(perms)) - 1
        for back, source, target in ((False, a, b), (True, b, a)):
            rows = tuple(item[0] for item in target)
            for i, (_, needs, force) in enumerate(source):
                if needs or force:
                    mask &= support(back, i, needs, force, rows)
                    if not mask:
                        return 0
        return mask

    data = _partitions()
    checked = survivors = 0
    for chords in _wheels():
        if deadline is not None and monotonic() >= deadline:
            return checked, survivors, False
        checked += 1
        g, cuts, caps = _profiles(chords, data)
        # После проверки троек счётчиков требуем конкретную биекцию.
        # Отсутствие партнёра у любой половины исключает весь разрез.
        while cuts:
            active = {
                u
                for u in cuts
                if any(_compatible(caps[u], caps[v]) and possible(cuts[u], cuts[v]) for v in cuts)
            }
            if len(active) == len(cuts):
                break
            cuts = {u: cuts[u] for u in active if _V - u in active}
        if not cuts:
            continue
        survivors += 1
        g = [set(row) for row in g]
        limit = max(sum(len(g[i] - u) for i in u) for u in cuts)
        targets = {v: [sum(1 << y for y in g[j] - v) for j in sorted(v)] for v in cuts}
        # Достаточно неупорядоченных пар половин. Перестановка слоёв
        # заменяет биекцию обратной, а матрицу покрытия транспонирует.
        halves = list(cuts)
        for t, u in enumerate(halves):
            source = sorted(u)
            rows = [tuple(i for i, v in enumerate(source) if v in g[x]) for x in _V - u]
            for v in halves[t:]:
                mask = possible(cuts[u], cuts[v])
                while mask:
                    bit = mask & -mask
                    mask ^= bit
                    p = perms[bit.bit_length() - 1]
                    images = [targets[v][j] for j in p]
                    covered = 0
                    for row in rows:
                        seen = 0
                        for j in row:
                            seen |= images[j]
                        covered += seen.bit_count()
                    if 36 - covered <= limit:
                        return checked, survivors, False
    return checked, survivors, deadline is None or monotonic() < deadline


def _verified(deadline):
    # Нативный перебор не прерывается внутри C++. При малом остатке
    # бюджета используем Python с контролем времени на каждом колесе.
    if deadline is None or deadline - monotonic() >= 0.010:
        try:
            from ._native import free_cuts_verified
        except ImportError:
            pass
        else:
            if deadline is None or deadline - monotonic() >= 0.010:
                return free_cuts_verified() and (deadline is None or monotonic() < deadline)
    return _proof(deadline) == (196, 14, True)


_completed = False


def excluded(p: Spec, deadline: float | None = None) -> bool:
    """Только для цилиндра. При True его диаметр строго больше трёх."""
    global _completed
    if p != Spec(12, 3, 3, 1):
        return False
    # В кэш попадает только подтверждённое исключение после полного обхода.
    if not _completed and _verified(deadline):
        _completed = True
    return _completed
