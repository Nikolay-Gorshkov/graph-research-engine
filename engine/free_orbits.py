"""Граф на двух копиях Z_h для чётного числа позиций N в колесе.

Координата вершины имеет вид (x,b), где b=0,1. По модулю C число x
задаёт цилиндр, а по модулю WC — колесо. Внутри доли b действуют
симметричные сдвиги A или B с добавленным нулём. Переходы между долями
совершаются сдвигами J из первой доли во вторую и −J обратно. Два
обязательных сдвига 0 и −WC задают цикл каждого колеса.

За два шага в собственной доле покрыты (A+A)∪(J−J) или (B+B)∪(J−J),
в противоположной — J+(A∪B) с точностью до знака. Для любой из трёх
квот добавляем один сдвиг между долями либо симметричные шаги в обеих.
Берём наибольший прирост числа покрытых пар на единицу степени, без
отмены предыдущих решений. В начале каждого шага обслуживаем уровень
с наибольшей недостающей долей квоты. Если очередной шаг невозможен,
оценки нет. Это достаточная конструкция, минимальность из неё не следует.

Реализация на Python используется при отсутствии быстрого модуля и для
выдачи рёбер. При проверке связности цилиндра межцилиндровые связи
исключаются.
"""

from math import gcd

from .free_model import Spec


def edges(p: Spec):
    n, k, w, l, c, m = p.n, p.k, p.w, p.l, p.c, p.m
    if n % 2 or n * w * c > 128:
        return
    h = n * w * c // 2
    full = (1 << h) - 1

    def rot(x, y):
        return ((x << y) & full) | (x >> (h - y))

    def pair(x, y):
        return rot(x, y) | rot(x, h - y)

    pools = [[], [], []]
    for t in range(1, h):
        pools[2 if t % c else 1 if t % (w * c) else 0].append(t)
    a = b = aa = bb = 1
    j = 1 | (1 << (h - w * c))
    neg = 1 | (1 << (w * c))
    jj = j | neg
    cross = j
    left = [k - 2, l, m]
    target = [k, l, m]
    while sum(left):
        g = max((i for i in range(3) if left[i]), key=lambda i: left[i] / target[i])
        score = -1
        chosen = None
        # Одинарное ребро в каждой доле можно дать только антиподом,
        # остальные внутренние шаги идут парами. Если квота чётная,
        # расходовать последнюю единичную возможность нельзя. Иначе
        # оставшуюся нечётную часть уже нечем было бы заполнить.
        singles = sum(not (j >> t) & 1 for t in pools[g])
        singles += h % 2 == 0 and h // 2 in pools[g] and not (a >> (h // 2)) & 1
        reserve = left[g] % 2 == 0 and singles == 1
        for t in () if reserve else pools[g]:
            if (j >> t) & 1:
                continue
            delta = rot(neg, t) | rot(j, h - t)
            value = (
                2 * (rot(a | b, t) & ~cross).bit_count()
                + (delta & ~(aa | jj)).bit_count()
                + (delta & ~(bb | jj)).bit_count()
            )
            if value > score:
                score = value
                chosen = ("j", t, delta)
        for step in (1, 2):
            if step > left[g] or (step == 1 and reserve):
                continue
            x, y, s = 0, 0, 0
            image = cross
            for idx, (cur, seen) in enumerate(((a, aa), (b, bb))):
                best = -1
                for t in pools[g]:
                    if t > h // 2 or 1 + (2 * t != h) != step or (cur >> t) & 1:
                        continue
                    value = (pair(cur | pair(1, t), t) & ~(seen | jj)).bit_count() + 2 * (
                        pair(j, t) & ~image
                    ).bit_count()
                    if value > best:
                        best = value
                        pick = t
                if best < 0:
                    break
                if not idx:
                    x = pick
                    image |= pair(j, x)
                else:
                    y = pick
                s += best
            if x and y and s > step * score:
                score = s / step
                chosen = ("a", x, y, step)
        if not chosen:
            return
        if chosen[0] == "j":
            _, t, delta = chosen
            cross |= rot(a | b, t)
            jj |= delta
            j |= 1 << t
            neg |= 1 << (h - t)
            left[g] -= 1
        else:
            _, x, y, step = chosen
            a |= pair(1, x)
            b |= pair(1, y)
            aa |= pair(a, x)
            bb |= pair(b, y)
            cross |= pair(j, x) | pair(j, y)
            left[g] -= step
    # Сдвиги в своём цилиндре должны порождать всю группу его позиций.
    # Нулевой стык между долями позволяет проходить по J в обе стороны.
    if gcd(h, *(t for t in range(c, h, c) if ((a | b | j) >> t) & 1)) != c:
        return None
    if c > 1 and gcd(c, *(t for t in range(1, h) if ((a | b | j) >> t) & 1)) != 1:
        return None

    def label(x, b):
        return (x % c * w + (x // c) % w) * n + 2 * (x // (w * c)) + b

    out = []
    for x in range(h):
        for part, row in enumerate((a, b)):
            for y in range(x + 1, h):
                if (row >> (y - x)) & 1:
                    out.append((label(x, part), label(y, part)))
        for t in range(h):
            if j >> t & 1:
                out.append((label(x, 0), label((x + t) % h, 1)))
    return out
