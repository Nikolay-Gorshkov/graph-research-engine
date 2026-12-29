"""Два ряда с циклическими сдвигами для свободного колеса.

В каждом ряду m=ceil(N/2) вершин. Горизонтальные рёбра задают пары
шагов ±a в первом ряду и ±b во втором. Между рядами идут рёбра
A_i B_{i+s}. Два обязательных сдвига 0 и 1 дают гамильтонов цикл
A_0 B_1 A_1 ... A_{m−1} B_0 A_0. Ни один горизонтальный шаг не обязан
совпадать в двух рядах. В частности, можно пользоваться разными
шагами до и после перехода.

Для нечётного N удаляем A_0. Соединяем B_0 с B_1, восстанавливая
цикл. Для каждой пары шагов из A_0 соединяем двух её соседей, остальные
соседи B_s соединяются попарно. При совпадениях рёбер построение
отклоняем. Новый диаметр устанавливаем заново, так как после удаления
вершины прежние кратчайшие пути могут исчезнуть.
"""

from functools import lru_cache
from math import isqrt

try:
    from ._native import free_odd_wheel as _fast_odd
except ImportError:
    _fast_odd = None


# Системы образующих на двух копиях Z. Каждая задаёт целое семейство
# графов по модулю m. В тройке указаны положительные шаги в A, шаги
# в B и дополнительные сдвиги A→B. Подобраны заранее по покрытию
# отрезков смещений. Значений диаметра или графов по порядкам здесь нет.
_SHORT = {
    4: ((2,), (5,), ()),
    5: ((2,), (7,), (12,)),
    6: ((8,), (15,), (11, 13)),
    7: ((8,), (2,), (13, 27, 32)),
    8: ((13, 8), (10, 4), (25, 27)),
    9: ((19,), (47,), (4, 10, 21, 33, 35)),
    10: ((2, 38), (44, 41), (8, 17, 26, 35)),
}
_LONG = {
    4: ((8,), (5,), ()),
    5: ((16,), (13,), (22,)),
    6: ((3,), (13,), (29, 50)),
}


def _steps(n, k):
    """Прямое правило без перебора, масштаб зависит от длины ряда."""
    if not 3 <= k <= 10 or k >= n or n * k % 2:
        return None
    if k == 3:
        # При трёх сдвигах получаем обычное хордальное кольцо.
        return (), (), (isqrt(n // 2),)
    # При росте модуля одни и те же суммы сдвигов перестают покрывать
    # ряд. На следующих диапазонах берём более широкое покрытие.
    # Коэффициенты подобраны экспериментально для целых интервалов.
    # Они задают только рёбра. Диаметр проверяется заново для каждого N.
    if k == 4:
        if 25 <= n <= 34:
            return (6,), (3,), ()
        if 68 <= n <= 88:
            return (9,), (6,), ()
        if 89 <= n <= 160:
            return (12,), (9,), ()
        if 161 <= n <= 196:
            return (15,), (9,), ()
    if k == 5:
        if 60 <= n <= 104:
            return (2,), (8,), (13,)
        if 140 <= n <= 156:
            return (33,), (49,), (19,)
        if 192 <= n <= 288:
            return (19,), (16,), (44,)
    if k == 6:
        if 88 <= n <= 96:
            return (26,), (11,), (17, 4)
        if 128 <= n < 186:
            return (8,), (5,), (34, 28)
        if 240 <= n <= 272:
            return (7,), (19,), (44, 60)
    if k == 7 and 192 <= n <= 288:
        return (37,), (13,), (30, 41, 33)
    if k == 8:
        if 164 <= n <= 192:
            return (65,), (24,), (19, 15, 27, 36)
        if 193 <= n <= 288:
            return (20,), (21,), (47, 25, 15, 3)
    if k == 10 and 164 <= n <= 224:
        return (3,), (28,), (60, 37, 46, 16, 54, 5)
    # Меняем масштаб за единицу до границы Мура. Это не нижняя оценка.
    if k == 4 and n >= k * (1 + 3 + 9 + 27):
        return (15,), (19,), ()
    if k in _LONG and n >= k * (1 + (k - 1) + (k - 1) ** 2):
        return _LONG[k]
    return _SHORT[k]


def _rows(n, k):
    """Заданный цикл не входит в списки сдвигов. Храним все рёбра в масках."""
    steps = _steps(n, k)
    if steps is None:
        return None
    first, second, extra = steps
    m = (n + 1) // 2
    deleted = n % 2
    rows = [0] * n

    def link(x, y):
        if deleted and (not x or not y):
            return
        x -= deleted
        y -= deleted
        if x != y:
            rows[x] |= 1 << y
            rows[y] |= 1 << x

    # A_i получает номер 2i, B_i — 2i−1 по модулю 2m. При удалении
    # нулевой позиции у оставшихся вычитается единица.
    for i in range(m):
        a, b = 2 * i, (2 * i - 1) % (2 * m)
        for t in first:
            link(a, (a + 2 * t) % (2 * m))
        for t in second:
            link(b, (b + 2 * t) % (2 * m))
        for s in (0, 1, *extra):
            link(a, (b + 2 * s) % (2 * m))
    if deleted:
        link(2 * m - 1, 1)
        for t in first:
            link(2 * (t % m), 2 * (-t % m))
        for x, y in zip(extra[::2], extra[1::2]):
            link((2 * x - 1) % (2 * m), (2 * y - 1) % (2 * m))
    # Вырождения по малому модулю (петли, антиподы, повторы) не должны
    # давать ложную оценку. Проверяем также полный выделенный цикл.
    if any(row.bit_count() != k or not row & (1 << ((i + 1) % n)) for i, row in enumerate(rows)):
        return None
    return rows


@lru_cache(maxsize=384)
def _balls(steps, d):
    """Маски смещений путей длины до d на двух бесконечных рядах.

    В каждой маске бит d*w+i соответствует смещению i. Начала путей
    можно одновременно переносить, поэтому достаточно трёх масок AA,
    AB и BB. Смещения BA противоположны AB. Для AA и AB дописываем
    последнее ребро, для BB при переходе между рядами приписываем
    первое B→A перед путём AB. Сдвиг всех масок на w сохраняет пути
    меньшей длины и не даёт потерять отрицательные смещения.
    """
    left, right, more = steps
    if not d:
        return 1, 0, 1
    aa, ab, bb = _balls(steps, d - 1)
    w = max(1, *left, *right, *more)
    x, y, z = aa << w, ab << w, bb << w
    for s in left:
        x |= (aa << (w - s)) | (aa << (w + s))
    for s in right:
        y |= (ab << (w - s)) | (ab << (w + s))
        z |= (bb << (w - s)) | (bb << (w + s))
    for s in (0, 1, *more):
        x |= ab << (w - s)
        y |= aa << (w + s)
        z |= ab << (w - s)
    return x, y, z


def _even_diameter(m, steps):
    """Точный диаметр по проекции путей на два ряда длины m.

    Любой путь по модулю m поднимается на бесконечные ряды с теми же
    сдвигами. Обратно, проекция сохраняет каждое ребро. Чтобы проверить
    покрытие, сворачиваем маски по модулю m операциями ИЛИ с копиями,
    сдвинутыми на m, 2m, 4m и далее. После j операций учтены все блоки
    с номерами от 0 до 2**j-1. Общий сдвиг начала масок несущественен.
    """
    left, right, more = steps
    width = max(1, *left, *right, *more)
    # В каждом ряду заданные шаги положительны и различны. При m > 2w
    # они различны также с учётом знаков. Поперечные шаги могут совпасть
    # до редукции только у кубического кольца при дополнительном шаге 1.
    if 2 * width >= m or width == 1:
        if len({s % m for s in (0, 1, *more)}) != 2 + len(more):
            return None
        for row in (left, right):
            mods = {j % m for s in row for j in (s, -s)}
            if 0 in mods or len(mods) != 2 * len(row):
                return None
    full = (1 << m) - 1
    k = 2 + len(more) + 2 * len(left)
    # Шар радиуса два содержит не более 1+k² вершин.
    d = 1 if k == 2 * m - 1 else 2
    if 2 * m > k * k + 1:
        d = 3
    while True:
        a, b, c = _balls(steps, d)
        shift = m
        while shift <= d * width * 2:
            a |= a >> shift
            b |= b >> shift
            c |= c >> shift
            shift *= 2
        if a & b & c & full == full:
            return d
        d += 1


def _odd_diameter(rows):
    """Для нечётного порядка расширяем шары всех источников одновременно."""
    if not rows:
        return None
    edges = list(_edges(rows))
    full = (1 << len(rows)) - 1
    reach = [row | (1 << i) for i, row in enumerate(rows)]
    d = 1
    while min(reach) != full:
        new = reach.copy()
        for x, y in edges:
            new[x] |= reach[y]
            new[y] |= reach[x]
        reach = new
        d += 1
    return d


def _edges(rows):
    for i, row in enumerate(rows):
        bits = row >> (i + 1)
        while bits:
            bit = bits & -bits
            yield i, i + bit.bit_length()
            bits ^= bit


@lru_cache(maxsize=256)
def upper(n: int, k: int) -> int | None:
    """Верхняя граница по одному конкретному колесу без подбора вариантов.

    Для больших порядков ограничиваем стоимость проверки. Это ограничение
    времени и памяти, а не утверждение о существовании колёс.
    """
    if n > 512:
        return None
    steps = _steps(n, k)
    if steps is None:
        return None
    if n % 2:
        if _fast_odd is not None:
            return _fast_odd(n, k, steps) or None
        return _odd_diameter(_rows(n, k))
    return _even_diameter(n // 2, steps)


def chords(n: int, k: int) -> list[tuple[int, int]]:
    """Свидетель верхней границы, пустой список вне области построения."""
    if n > 512:
        return []
    rows = _rows(n, k)
    if not rows:
        return []
    return [(x, y) for x, y in _edges(rows) if 1 < y - x < n - 1]


def edges(p):
    extra = chords(p.n, p.k)
    if not extra:
        return None
    return extra + [(x, (x + 1) % p.n) for x in range(p.n)]
