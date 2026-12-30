"""Явные колёса и паросочетания для N=2K+2 из §3.3 НИР.

Номер 2i означает i⁺, номер 2i+1 означает i⁻. Перестановка f меняет
младший бит. Нумерацию вдоль цикла вводим после выбора стрелок.
"""

from .free_model import Spec

Edge = tuple[int, int]


def _arrows(m: int) -> tuple[list[Edge], list[int]]:
    """Рёбра колеса и порядок его цикла при m=4t либо 4t+1."""
    t = m // 4
    z = m if m % 2 else m - 1
    h = (z - 1) // 2
    edges = []
    for i in range(z):
        # Стрелка из i⁺ в i+1, из i⁻ в i+h. При m=4 из i⁻ идём в z.
        plus = {1}
        if z < m and m > 4 and i in (0, 2):
            plus.add(h + 1)
        plus.update(range(2, 2 + t - len(plus)))
        for j in range(1, 2 * t + 1):
            target = (i + j) % z if j <= h else z
            source = 2 * i + int(j not in plus)
            edges.extend(((source, 2 * target), (source, 2 * target + 1)))

    if m == 4:
        return edges, [0, 2, 4, 1, 6, 5, 7, 3]
    order = []
    i = 0
    for _ in range(z):
        order.append(2 * i)
        if z < m and i in (0, 2):
            order.append(2 * z + i // 2)
        order.append(2 * ((i + 1) % z) + 1)
        i = (i + h + 1) % z
    return edges, order


def _wheel(k: int) -> tuple[list[Edge], list[int]]:
    """Рёбра в исходной нумерации и порядок гамильтонова цикла."""
    n = 2 * k + 2
    if k % 4 in (0, 3):
        return _arrows(k + 1)

    # Здесь f не используется. При W=3, L=2 соединяем равные номера.
    v = k // 2
    steps = range(1, v + 1) if k % 2 else [*range(1, v), v + 2]
    base = [(x, (x + step) % n) for step in steps for x in range(n)]
    if k % 2:
        base.extend((x, x + n // 2) for x in range(n // 2))
    return base, list(range(n))


def twin_edges(p: Spec) -> list[Edge] | None:
    """Свидетельство для цилиндра или блока. Два шага через любой третий слой.

    Между всеми колёсами соединяем x с f(x). Остальные паросочетания
    задаём как x ↦ f(x+j). Последним берём сдвиг на два до перенумерации.
    Он сохраняет чётность, а f меняет её. Поэтому все циклы резервной
    перестановки чётны и нечётный остаток квоты достижим даже при нечётном
    числе слоёв.
    """
    if p.n != 2 * p.k + 2 or p.w < 2 or p.w * p.c < 3:
        return None
    if p.l < p.w - 1 or p.m < p.w * (p.c - 1):
        return None
    arrows = p.k % 4 in (0, 3)
    if not arrows and (p.w, p.l, p.c) != (3, 2, 1):
        return None

    from .free_pairs import _assemble

    n = p.n
    count = max(p.l // (p.w - 1), p.m // (p.w * (p.c - 1)) if p.c > 1 else 0)
    edges, order = _wheel(p.k)
    pos = [0] * n
    for i, x in enumerate(order):
        pos[x] = i
    base = [(pos[x], pos[y]) for x, y in edges]
    if arrows:
        shifts = [0, 1, *range(3, n), 2][:count]
        rows = [[pos[((x + j) % n) ^ 1] for j in shifts] for x in order]
        spare = [pos[((x + 2) % n) ^ 1] for x in order]
    else:
        rows = [[x] for x in range(n)]
        spare = order
    return _assemble(p, base, rows, spare)


def antipodal_edges(p: Spec) -> list[Edge] | None:
    """§3.1. Колесо диаметра 3 при D₁*=2, цилиндр диаметра 2.

    В K_{m,m} без пар A_i B_i берём гамильтонов цикл
    A_i, B_{i+2}, A_{i+1}, ... . Между слоями соединяем каждую
    пару с обеими вершинами одноимённой пары. Все вершины вне пары
    имеют в ней соседа. Сдвиги индекса пары дают остальные
    паросочетания, причём последнее меняет долю.
    """
    if p.stage != 2 or p.n != 2 * p.k + 2 or p.l < 2 * (p.w - 1):
        return None

    from .free_pairs import _assemble

    m = p.k + 1
    a = [2 * i for i in range(m)]
    b = [2 * ((i - 2) % m) + 1 for i in range(m)]
    base = [(a[i], b[j]) for i in range(m) for j in range(m) if i != j]
    count = p.l // (p.w - 1)
    rows = [[] for _ in range(p.n)]
    spare = [0] * p.n
    for i in range(m):
        for left, right in ((a, b), (b, a)):
            rows[left[i]] = [(left, right)[j % 2][(i + j // 2) % m] for j in range(count)]
            spare[left[i]] = right[i - 1]
    return _assemble(p, base, rows, spare)
