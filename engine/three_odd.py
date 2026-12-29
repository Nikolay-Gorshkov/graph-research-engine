"""Три слоя с L=2 на нечётном основании N=2m+1 при чётном K=m.

Инволюция f меняет местами знаки в каждой паре i⁺, i⁻ и фиксирует o.
При i<j ведём из j⁺ (для чётного i) или j⁻ (для нечётного i) звезду
к обоим концам i. В паре j степени равны (m−1,m−1) для чётного j
и (m,m−2) для нечётного. В блоке пар 2t,2t+1 обозначим концы через
A,B и C,D. Добавляем oA, oD и BD. Все концы блока получают степень m,
у o также m соседей.

В блоке есть путь A,C,B,D. Проходим блоки, чередуя направление, так
что стыки D–D и A–A входят в звёзды. Замыкаем путь через o.

Основание имеет диаметр не более двух по 2K>N−2. Между каждыми двумя
слоями соединяем i с f(i). Из i достигаются f(i) напрямую и i через
третий слой. Остальные цели покрывают f(H(i)) и H(f(i)), где H(i) —
соседи в основании. Действительно, между любыми двумя парами звезда
и её образ дают все четыре ребра, а у o есть сосед в каждой паре.
Таким образом, цилиндр имеет диаметр два, так как он неполный.
"""

from itertools import combinations


def candidate(n, k):
    """Возвращает хорды и внешние рёбра, вне области построения возвращает None."""
    m = k
    if n != 2 * m + 1 or m < 2 or m % 2:
        return None
    center = 2 * m

    def adjacent(x, y):
        """Проверяет ребро в исходной нумерации без хранения матрицы."""
        if x > y:
            x, y = y, x
        if y == center:
            return x % 4 in (0, 3)
        if x % 4 == 1 and y == x + 2:  # Ребро BD внутри блока.
            return True
        return x // 2 < y // 2 and y % 2 == (x // 2) % 2

    order = [center]
    for t in range(m // 2):
        a, b, c, d = range(4 * t, 4 * t + 4)
        order.extend((d, b, c, a) if t % 2 else (a, c, b, d))

    position = [0] * n
    for i, x in enumerate(order):
        position[x] = i
    h = tuple(
        (i, j) for i, j in combinations(range(n), 2) if 1 < j - i < n - 1 and adjacent(order[i], order[j])
    )
    perm = [position[x ^ 1] if x != center else position[x] for x in order]
    e = tuple((a * n + i, b * n + perm[i]) for a, b in combinations(range(3), 2) for i in range(n))
    return h, e
