"""Явные рёбра совместных минимумов по § 4.6 и приложению В для любого g."""

from itertools import combinations

from .free_model import Spec

Edge = tuple[int, int]


def _pi(x: int, s: int) -> int:
    m = 2 * s - 1
    return m if x == m else (x + s - 1) % m


def _wheel(s: int, k: int, groups: int) -> tuple[list[Edge], list[int]]:
    d = 2 * s
    m = d - 1
    edges = []
    # При g>=2 из g-1 < 2gs/(2K+1) следует K < 2s. Поэтому
    # степень K-g+1 внутри группы набирается целыми факторами J_i.
    for offset in range(0, groups * d, d):
        for i in range(d - 2 - k + groups, m):
            edges.append((offset + m, offset + i))
            edges.extend((offset + (i - j) % m, offset + (i + j) % m) for j in range(1, s))
    for i, j in combinations(range(groups), 2):
        if groups >= 3 and i == 0 and j == groups - 1:
            i, j = j, i  # сдвиги соседних групп направлены по кругу
        edges.extend((i * d + x, j * d + _pi(x, s)) for x in range(d))

    def cycle(i: int) -> list[int]:
        return [m, i] + [(i + j) % m for x in range(1, s) for j in (2 * x, -2 * x)]

    path = cycle(s - 1)
    if groups == 1:
        order = path
    elif groups == 2:
        # Разомкнуть первый цикл в ребре (∞,s−1), второй в его образе.
        order = path[1:] + path[:1] + [d + x for x in cycle(m - 2)]
    else:
        # Путь от π(x) до x, где 2x=s−1 по модулю m.
        x = (s - 1) * s % m
        start = path.index(_pi(x, s))
        step = 1 if path[start - 1] == x else -1
        order = [i * d + path[(start + step * j) % d] for i in range(groups) for j in range(d)]
    pos = [0] * (groups * d)
    for i, x in enumerate(order):
        pos[x] = i
    return edges, pos


def _disjoint(mate: dict[int, int], left: int, right: int, size: int):
    """Между двумя отрезками избежать рёбер первого паросочетания.

    Дополним запрещённые пары до биекции и сдвинем её аргумент на один.
    В обоих вызовах размер отрезка не меньше двух.
    """
    banned = [mate[left + i] for i in range(size)]
    taken = set(banned)
    unused = (x for x in range(right, right + size) if x not in taken)
    perm = [x if right <= x < right + size else next(unused) for x in banned]
    return ((left + i, perm[(i + 1) % size]) for i in range(size))


def _join(edges: list[Edge], s: int, groups: int, parts: int, quota: int) -> list[Edge]:
    """Повторить один граф, затем соединить разные части до заданной квоты."""
    d = 2 * s
    m = d - 1
    size = groups * d
    ext = groups * (parts - 1)
    total = parts * groups
    out = [(u + i * size, v + i * size) for i in range(parts) for u, v in edges]
    circle = [i * groups + j for j in range(groups) for i in range(parts)]
    if quota >= ext:
        from .free_pairs import _connect

        # Сдвиг аргумента на единицу оставляем для неполного раунда.
        # Перестановка x→π(x+1 mod d) вставляет ∞ после m−1 в цикл
        # x→x+s mod m. Так как gcd(s,m)=1, получаем один чётный цикл.
        rounds = quota // ext
        shifts = [0, *range(2, d), 1][:rounds]
        rows = [[_pi((x + offset) % d, s) for offset in shifts] for x in range(d)]
        spare = [_pi((x + 1) % d, s) for x in range(d)]
        _connect(out, d, circle, parts, quota, rows, spare)
        return out

    def port(i: int, j: int, z: int) -> int:
        r = j if j < i else j - groups  # номер внешней группы без своей части
        return i * d + (2 * (z * m // 6 - r)) % m

    mate = {}
    for i, j in combinations(range(total), 2):
        if i // groups != j // groups:
            for z, image in enumerate((0, 2, 4, 1, 3, 5)):
                u, v = port(i, j, z), port(j, i, image)
                mate[u], mate[v] = v, u
    free = [[x for x in range(i * size, (i + 1) * size) if x not in mate] for i in range(parts)]
    half = len(free[0]) // 2
    for i in range(parts):
        for u, v in zip(free[i][:half], free[(i + 1) % parts][half:]):
            mate[u], mate[v] = v, u
    out.extend((u, v) for u, v in mate.items() if u < v)

    # После первого паросочетания осталось <ext−1 связей. При нечётном
    # числе групп первую половину каждой соединяем со второй следующей.
    rem = quota - 1
    if rem % 2:
        for i in range(0, total, 1 if total % 2 else 2):
            left, right = d * circle[i], d * circle[(i + 1) % total]
            if total % 2:
                out.extend(_disjoint(mate, left, right + s, s))
            else:
                out.extend(_disjoint(mate, left, right, d))
    offsets = [i for i in range(1 + rem % 2, (total + 1) // 2) if i % parts]
    for offset in offsets[: rem // 2]:
        for i, left in enumerate(circle):
            right = circle[(i + offset) % total]
            out.extend(_disjoint(mate, d * left, d * right, d))
    return out


def joint_edges(p: Spec) -> list[Edge] | None:
    """Рёбра одного графа для всех пройденных этапов, включая циклы."""
    n, k, w, l, c, m = p.n, p.k, p.w, p.l, p.c, p.m
    g = (n + 2 * k) // (2 * k + 1)
    s, rest = divmod(n, 2 * g)
    if rest or s < 2 or not s + g - 1 <= k <= n - 2:
        return None
    a, b = g * (w - 1), g * w * (c - 1)
    deficit = max(0, n * (w - 1) - l * (2 * k + l))
    if l < a and (s < 6 * a - 4 or not deficit):
        return None
    if c > 1 and (l < a or m < b):
        outside = max(0, n * w * (c - 1) - m * (1 + 2 * k + 2 * l))
        if m < b and s < 6 * b - 4:
            return None
        if deficit + outside <= m * (m - 1) and not (c == 2 and outside):
            return None
    edges, pos = _wheel(s, k, g)
    if w > 1:
        edges = _join(edges, s, g, w, l)
    if c > 1:
        edges = _join(edges, s, g * w, c, m)
    labels = [i * n + x for i in range(w * c) for x in pos]
    return [(x, y) if x < y else (y, x) for u, v in edges for x, y in [(labels[u], labels[v])]]
