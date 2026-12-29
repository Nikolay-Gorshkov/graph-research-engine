"""Два шага на слоях K_{m,m}. Доказательство и область применимости в docs/bounds.md §4.9."""

from itertools import combinations

from . import multipartite


def is_base(n, k, chords):
    """После проверки квот цикл однозначно задаёт две доли полного двудольного H."""
    return n == 2 * k and all((a ^ b) & 1 for a, b in chords)


def impossible(m, w, l):
    """Условие только для фиксированного K_{m,m}, не для произвольного основания."""
    return (
        (l < w - 1 and m >= 2 * l)
        or (l == w - 1 and m > 2 * l and w % 4 >= 2)
        or (w, m, l) == (6, 10, 5)  # research/check_mixed_six.py
    )


def _oriented(w, skip):
    """Ориентирует K_W без первых K_skip с чётной исходящей степенью.

    Вне удалённой клики оставляем звезду с центром W−1 на конец.
    Направления её рёбер исправляют чётность в листьях. В центре
    остаётся чётное число дуг, так как всего рёбер чётное число.
    """
    if w == skip:
        return
    root = w - 1
    outgoing = [[] for _ in range(w)]
    for i, j in combinations(range(root), 2):
        if j >= skip:
            outgoing[i].append(j)
    for i in range(root):
        if len(outgoing[i]) % 2:
            outgoing[i].append(root)
        else:
            outgoing[root].append(i)
    for i, targets in enumerate(outgoing):
        assert len(targets) % 2 == 0
        for t, j in enumerate(targets):
            yield i, j, t % 2


def _extra(m, layers, degree, start=1):
    """Регулярная добавка без рёбер с равными локальными индексами в долях.

    На каждой паре слоёв для сдвига 1..m−1 есть две биекции, с обменом
    долей и без. Полный набор даёт 2(m−1)(W−1) внешних соседей.
    Остаток даёт циркулянт на слоях. При нечётных W и остатке одно
    паросочетание составлено из половин биекций на цикле слоёв.
    """
    if not degree:
        return
    n, w = 2 * m, len(layers)
    full, r = divmod(degree, w - 1)
    for a, b in combinations(range(w), 2):
        i, j = layers[a], layers[b]
        dist = min(b - a, w - b + a)
        half = w % 2 and r % 2
        whole = dist <= r // 2 + half and not (half and dist == 1)
        whole |= bool(r % 2 and 2 * dist == w)
        part = half and dist == 1
        for t in range(full + int(whole or part)):
            shift = start + t // 2
            flip = 1 - t % 2
            colors = range(2)
            if t == full and part:
                colors = [int(b - a == w - 1)]
                flip = 1
                # Если паросочетание с обменом уже использовано, берём
                # на этом сдвиге сначала тождественную биекцию, см. ниже.
            elif part and t == full - 1 and full % 2:
                flip = 0
            for x in range(m):
                for color in colors:
                    yield i * n + 2 * x + color, j * n + 2 * ((x + shift) % m) + (color ^ flip)


def _base(m, w, skip):
    n = 2 * m
    for i, j, color in _oriented(w, skip):
        for x in range(m):
            for target in range(2):
                yield i * n + 2 * x + color, j * n + 2 * x + target


def construct(m, w, l):
    """Строит переходы диаметра два в исходной нумерации или возвращает None."""
    d = w - 1
    if w < 2 or m < 3 or not d <= l <= 2 * m * d or impossible(m, w, l):
        return None
    n = 2 * m
    if l >= 2 * d:
        # Два партнёра в разных долях каждого слоя.
        result = [
            (i * n + 2 * x + a, j * n + 2 * x + b)
            for i, j in combinations(range(w), 2)
            for x in range(m)
            for a in range(2)
            for b in range(2)
        ]
        result.extend(_extra(m, range(w), l - 2 * d))
        return tuple(result)
    if w % 4 < 2:
        result = list(_base(m, w, 0))
        result.extend(_extra(m, range(w), l - d))
        return tuple(result)
    if l == d:
        if m <= 4 and w >= 3:
            groups = [range(0, n, 2), range(1, n, 2)]
            first = multipartite.construct(groups)
            if w == 3:
                return first
            # После треугольника остаётся чётное число пар слоёв.
            return first + tuple(_base(m, w, 3))
        if w >= 7:
            from .mixed_layers import construct as mixed

            return mixed(m, w)
        from .bipartite_seeds import construct as six_layers

        return six_layers(m)
    if w == 3:
        # На ориентированном треугольнике первая доля посылает два
        # ребра и принимает одно. Вторая получает недостающие два
        # соседа в треугольнике из вторых долей с тем же индексом.
        result = [
            (i * n + 2 * x, ((i + 1) % 3) * n + 2 * x + b)
            for i in range(3)
            for x in range(m)
            for b in range(2)
        ]
        result.extend(
            (i * n + 2 * x + 1, j * n + 2 * x + 1) for i, j in combinations(range(3), 2) for x in range(m)
        )
        return tuple(result)
    # Отдельная пара слоёв имеет по два перехода. Остальные слои
    # получают по одному дополнительному соседу со сдвигом на единицу.
    result = list(_base(m, w, 2))
    result.extend((2 * x + a, n + 2 * x + b) for x in range(m) for a in range(2) for b in range(2))
    result.extend(_extra(m, range(2, w), 1))
    result.extend(_extra(m, range(w), l - d - 1, start=2))
    return tuple(result)
