"""Воспроизводимый запрет D≤3 для трёх одинаковых кубических колёс на 12 вершинах.

Межслойные рёбра образуют паросочетание, по шесть на каждую пару
слоёв. Обозначим через U и V его концы в A и B, через X и Y оставшиеся
половины A и B. Из X в Y за три шага ведут лишь два вида пути.
Можно пройти через ребро U–V с внутренним шагом до и после него
или через одно внутреннее ребро третьего слоя C между двумя переходами.
Два перехода подряд немедленно возвращают в ту же вершину.

Поэтому каждый x в X имеет соседа в U, иначе доступно не более трёх y.
Если этот сосед u единственный, каждый вид пути должен дать по три цели.
Партнёры x в C и u в B тогда имеют всех трёх соседей в противоположной
половине своего слоя. Эти требования симметричны для обеих половин.

Для i в U и x в X от x до партнёра i в V нужен ровно один переход.
Если в A от x до i больше двух шагов, переход обязан быть средним,
то есть один из соседей x в U имеет образ, смежный с образом i.
В частности, при изолированном в V образе i таких x нет.
Для двух вершин U на внутреннем расстоянии больше трёх единственный
способ сократить его до трёх проходит через смежные образы в V.
Вершины разных половин не могут сократить расстояние таким способом.

Перебираем все хорды с точностью до симметрий цикла. Для каждого колеса
удаляем разбиения без допустимого партнёра для одной из половин.
Наконец, число не покрытых путями через U–V пар X×Y не может превышать
максимального размера разреза в C среди оставшихся разбиений. Каждое
ребро этого разреза обслуживает единственную пару. Отбор использует
только необходимые условия, без предположений об оптимальности колеса.
"""

from functools import cache
from itertools import combinations, permutations

from .free_model import Spec

_V = frozenset(range(12))
_I = range(6)


def _wheels(left=_V, chords=()):
    if not left:
        # Хорды упорядочены по меньшему концу.
        for sign in (-1, 1):
            for shift in _V:
                image = [(sign * i + shift) % 12 for i in range(12)]
                if tuple(sorted(tuple(sorted((image[x], image[y]))) for x, y in chords)) < chords:
                    return
        yield chords
        return
    x = min(left)
    for y in left - {x, x + 1, x + 11}:
        yield from _wheels(left - {x, y}, chords + ((x, y),))


def _profiles(chords):
    g = [{(i - 1) % 12, (i + 1) % 12} for i in _V]
    for x, y in chords:
        g[x].add(y)
        g[y].add(x)
    far = [_V - {i} - g[i] - set.union(*(g[j] for j in g[i])) for i in _V]
    distant = [far[i].intersection(*(far[j] for j in g[i])) for i in _V]

    def profile(u, x):
        def row(vertices):
            return tuple(i for i, v in enumerate(sorted(u)) if v in vertices)

        rows = []
        for i in sorted(u):
            opposite = g[i] & x
            if not opposite or distant[i] & x:
                return None
            force = len(opposite) == 1 or any(len(g[j] & u) == 1 for j in opposite)
            if force and far[i] & x:
                return None
            needs = tuple(row(g[j]) for j in far[i] & x) + tuple(row({j}) for j in distant[i])
            rows.append((row(g[i]), needs, force))
        return tuple(rows)

    cuts = {}
    for rest in combinations(range(1, 12), 5):
        u = frozenset((0, *rest))
        x = _V - u
        if (a := profile(u, x)) and (b := profile(x, u)):
            cuts[u], cuts[x] = a, b
    return g, cuts


@cache
def _proof():
    # Каждый бит отвечает одной из 6! биекций двух нумерованных половин.
    perms = list(permutations(_I))
    inv = {p: i for i, p in enumerate(perms)}
    inverse = [inv[tuple(p.index(j) for j in _I)] for p in perms]
    maps = [[sum(1 << t for t, p in enumerate(perms) if p[i] == j) for j in _I] for i in _I]

    @cache
    def support(i, j, neighbors, needs, force):
        if force and neighbors:
            return 0
        mask = maps[i][j]
        for group in needs:
            some = 0
            for x in group:
                for y in neighbors:
                    some |= maps[x][y]
            mask &= some
        return mask

    @cache
    def directed(a, b):
        mask = (1 << len(perms)) - 1
        for i, (_, needs, force) in enumerate(a):
            mask &= sum(support(i, j, row, needs, force) for j, (row, _, _) in enumerate(b))
            if not mask:
                break
        return mask

    @cache
    def reverse(mask):
        return sum(1 << j for i, j in enumerate(inverse) if mask >> i & 1)

    def possible(a, b):
        mask = directed(a, b)
        return mask and mask & reverse(directed(b, a))

    checked = survivors = 0
    for chords in _wheels():
        checked += 1
        g, cuts = _profiles(chords)
        while cuts:
            active = {u for u in cuts if any(possible(cuts[u], b) for b in cuts.values())}
            if len(active) == len(cuts):
                break
            cuts = {u: cuts[u] for u in active if _V - u in active}
        if not cuts:
            continue
        survivors += 1
        limit = max(sum(len(g[i] - u) for i in u) for u in cuts)
        for u, a in cuts.items():
            for v, b in cuts.items():
                mask = possible(a, b)
                while mask:
                    bit = mask & -mask
                    mask ^= bit
                    p = perms[bit.bit_length() - 1]
                    match = dict(zip(sorted(u), (sorted(v)[j] for j in p), strict=True))
                    missing = sum(
                        not any(match[i] in g[y] for i in g[x] & u) for x in _V - u for y in _V - v
                    )
                    if missing <= limit:
                        return checked, survivors, False
    return checked, survivors, True


def excluded(p: Spec) -> bool:
    """Только для цилиндра. При True его диаметр строго больше трёх."""
    return p == Spec(12, 3, 3, 1) and _proof()[2]
