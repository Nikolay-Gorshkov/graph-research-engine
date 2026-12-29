"""Циклические конструкции двукратных систем троек с заданным типом окрестности."""

from collections import Counter
from functools import lru_cache


def _profile(w, blocks):
    """Три сдвига каждой полной орбиты, содержащие 0, задают три ребра T_0."""
    adj = [[] for _ in range(w)]
    for a, b in blocks:
        for i, j in ((a, b), (-a, b - a), (-b, a - b)):
            adj[i % w].append(j % w)
            adj[j % w].append(i % w)
    if w % 3 == 0:
        i = w // 3
        adj[i] = [2 * i, 2 * i]
        adj[2 * i] = [i, i]
    sizes = []
    done = set()
    for i in range(1, w):
        if i not in done:
            v = i
            n = 0
            while v not in done:
                done.add(v)
                n += 1
                a, b = adj[v]
                v = a if a not in done else b
            sizes.append(n)
    return tuple(sorted(sizes))


@lru_cache(maxsize=48)
def _catalog(w, limit=5000):
    """Хранит по одному набору базовых троек на каждый найденный тип T_0."""
    if w % 3 == 2 or w % 4 == 2:
        return {}
    # Каждый шаг по окружности покрывается дважды, диаметр — один раз.
    # При 3 | W шаг W/3 уже покрыт двумя копиями короткой орбиты.
    demand = [0] + [2] * ((w - 1) // 2) + ([1] if w % 2 == 0 else [])
    if w % 3 == 0:
        demand[w // 3] = 0
    blocks = []
    by_step = [0] * len(demand)
    twice = [0] * len(demand)
    for a in range(1, w):
        for b in range(a + 1, w):
            # Среди сдвигов с нулём берём лексикографически первый.
            # Строгое сравнение одновременно исключает короткую орбиту.
            if (a, b) >= min((b - a, w - a), (w - b, w + a - b)):
                continue
            counts = Counter(min(x, w - x) for x in (a, b, b - a))
            if all(counts[i] <= demand[i] for i in counts):
                for i in counts:
                    by_step[i] |= 1 << len(blocks)
                    if counts[i] == 2:
                        twice[i] |= 1 << len(blocks)
                blocks.append(((a, b), tuple(counts.items())))

    chosen = []
    found = {}

    def visit(live):
        nonlocal limit
        limit -= 1
        best = len(blocks) + 1
        for i, remaining in enumerate(demand):
            if remaining:
                options = live & by_step[i]
                if not options:
                    return
                if options.bit_count() < best:
                    best, choices = options.bit_count(), options
        if best > len(blocks):
            found.setdefault(_profile(w, chosen), tuple(chosen))
            return
        while choices and limit > 0:
            pick = choices & -choices
            choices ^= pick
            block, counts = blocks[pick.bit_length() - 1]
            child = live
            for i, count in counts:
                demand[i] -= count
                child &= ~(twice[i] if demand[i] else by_step[i])
            chosen.append(block)
            visit(child)
            chosen.pop()
            for i, count in counts:
                demand[i] += count
            # В дочерней задаче этот блок мог повториться. В следующих ветвях
            # исключаем его, чтобы не перебирать перестановки одного набора.
            live ^= pick

    visit((1 << len(blocks)) - 1)
    return found


def cyclic(sizes):
    """Разворачивает базовые тройки. Неудача в циклическом подклассе ничего не исключает."""
    w = 1 + sum(sizes)
    blocks = _catalog(w).get(sizes)
    if blocks is None:
        return None
    triples = [tuple(sorted((i, (a + i) % w, (b + i) % w))) for a, b in blocks for i in range(w)]
    if w % 3 == 0:
        step = w // 3
        triples.extend([(i, i + step, i + 2 * step) for i in range(step)] * 2)
    return tuple(triples)
