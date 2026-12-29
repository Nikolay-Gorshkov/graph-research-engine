"""Объединение малых слоёв чётного порядка в одинаковые большие.

Положим h=2m+2, N=th, m≥3, t≥3. В большом слое t малых колёс
степени m, между каждой парой малых колёс одно паросочетание.
Степень большого основания K=m+t−1. Между разными большими слоями
также соединяем все пары малых колёс паросочетаниями, L=t(W−1).
Нужны диаметр два как у большого основания, так и у всего цилиндра,
а также гамильтонов цикл в основании. Добавочные рёбра не влияют
на оптимальность, поскольку основание остаётся неполным.

При m≡0,3 (mod 4) везде применяем одну инволюцию из three_layers.
Всякая тройка малых колёс имеет диаметр два и в большом основании,
и во всём цилиндре. В иных случаях требуется t≥4. Внутри большого
слоя повторяем конструкцию multilift.candidate для t слоёв. При этом
в каждой особой четвёрке переход i→j меняет (c,z) на (c+1,z+αc+eᵢⱼ)
над F₂. Здесь α=0 при нечётном t и α=1 при чётном t. При α=0 e —
индикатор соседства в цикле, при α=1 — индикатор дуги турнира
с одной доминирующей вершиной и регулярной остальной частью.

Из большого слоя A в B на всех парах малых колёс сохраняем ту же
формулу с e=α[A<B]. Это обратимые переходы с нужной симметрией.
Для разных групп меток, одной обычной пары или особых меток разных
цветов подходят пути из multilift. Для особых меток одного цвета
нужны обе поправки к z при двух переходах. Через малое колесо d≠i
внутри A поправка равна eᵢd+α+e. Через малое колесо d≠j внутри B
поправка равна e+eⱼd, так как e_dj=eⱼd+α. При нечётном t в каждой
строке eᵢd встречаются оба значения. При чётном t строка постоянна
лишь у доминирующей вершины. Если i и j обе доминирующие, поправки
в двух больших слоях различаются на α=1. Значит диаметр равен двум.

Достройка внешней степени использует сдвиги из multilift._transitions.
"""

from itertools import combinations
from math import isqrt

from . import multilift, three_layers
from .codec import pairs, ring


def _parameters(n, k, w, l):
    """Возвращает параметры малых колёс, не порождая рёбер."""
    if n % 2 or k < 3 or n <= 2 * k + 2 or w < 2 or n * w > 4096:
        return None
    if not 3 * (w - 1) <= l <= n * (w - 1) or (w == 2 and l == n - 1) or (w > 16 and l > (n - 1) * (w - 1)):
        return None
    # t и m+1 — корни x²-(K+2)x+N/2, пробуем сначала меньший t.
    disc = (k + 2) ** 2 - 2 * n
    if disc < 0 or isqrt(disc) ** 2 != disc:
        return None
    root = isqrt(disc)
    for t in ((k + 2 - root) // 2, (k + 2 + root) // 2):
        m = k + 1 - t
        if m >= 3 and 3 <= t <= l // (w - 1) and (t >= 4 or m % 4 in (0, 3)):
            return m, t
    return None


def applies(n, k, w, l):
    """Проверяет область объединения слоёв и ограничения канонизации."""
    return _parameters(n, k, w, l) is not None


def _ordinary(m):
    """Гамильтонов путь из 0 в его образ 1 для трёхслойной инволюции.

    В двух начальных случаях проверяем пути непосредственно. При каждом
    добавлении четырёх пар между двумя первыми чётными вершинами вставляем
    проход по восьмёрке. Его концы лежат в первых двух новых парах, смежных
    со всеми старыми чётными вершинами. Первое ребро остаётся чётным.
    """
    first = 4 if m % 4 == 3 else 5
    path = [0, 4, 2, 5, 6, 3, 7, 1] if first == 4 else [0, 2, 4, 6, 8, 5, 9, 3, 7, 1]
    for z in range(first, m + 1, 4):
        path[1:1] = [2 * z + v for v in (0, 3, 7, 5, 6, 1, 4, 2)]
    edges = [(u, 2 * j + b) for u, j in three_layers._stars(m + 1, first) for b in (0, 1)]
    return edges, path


def _colored(m):
    """Гамильтонов путь между особыми метками 0 и 2 разных цветов.

    Для m≥10 идём из 0 по 1 в X₀, затем по циклу multilift в обратном
    направлении до X₂ и по ребру X₂X₁ к двум оставшимся особым меткам.
    Для m=5,6,9 даны явные пути. Метки 2 и 3 взаимозаменяемы в малом
    основании, поэтому можем закончить в любой из них.
    """
    h = 2 * m + 2
    chords, pos = multilift._wheel(m - 1)
    cycle = [0] * h
    for x, i in enumerate(pos):
        cycle[i] = x
    edges = [(cycle[i], cycle[j]) for i, j in ring(h) + chords]
    if m == 5:
        path = [0, 1, 4, 7, 3, 8, 6, 11, 5, 9, 10, 2]
    elif m == 6:
        path = [0, 1, 4, 3, 6, 5, 8, 7, 10, 9, 13, 11, 12, 2]
    elif m == 9:
        path = [0, 1, 4, 3, 6, 8, 5, 9, 12, 7, 10, 13, 14, 11, 17, 15, 19, 16, 18, 2]
    else:
        path = [0, 1, 4, *reversed(cycle[6:]), 6, 3, 2]
    return edges, path


def _wheel(m, t):
    """Замыкает пути по порядку копий, подбирая выход к нулю следующей."""
    h = 2 * m + 2
    n = h * t
    special = m % 4 in (1, 2)
    small, path = _colored(m) if special else _ordinary(m)
    edges = [(i * h + x, i * h + y) for i in range(t) for x, y in small]
    for i, j in combinations(range(t), 2):
        for x in range(h):
            y = multilift._special(i, j, t, x) if special and x < 4 else x ^ 1
            edges.append((i * h + x, j * h + y))

    pos = [0] * n
    for i in range(t):
        swap = special and multilift._special((i + 1) % t, i, t, 0) == 3
        for j, x in enumerate(path):
            pos[i * h + (x ^ int(swap and x in (2, 3)))] = i * h + j
    chords = pairs((pos[x], pos[y]) for x, y in edges if abs(pos[x] - pos[y]) not in (1, n - 1))
    if special:
        # Внешняя нумерация 2z+c вместо 2c+z, младший бит задаёт цвет.
        for i in range(t):
            a = i * h + 1
            pos[a], pos[a + 1] = pos[a + 1], pos[a]
    return chords, pos


def candidate(n, k, w, l):
    """Возвращает хорды большого слоя и межслойные рёбра либо None."""
    params = _parameters(n, k, w, l)
    if params is None:
        return None
    m, t = params
    h, pos = _wheel(m, t)
    twist = m % 4 in (1, 2) and t % 2 == 0
    return h, multilift._transitions(n, w, l, m + 1, t, pos, twist)
