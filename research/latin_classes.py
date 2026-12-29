"""Число классов соединений диаметра четыре при (N,K,W,L)=(2m,2m−2,3m,1).

Запуск из корня репозитория python3 -B research/latin_classes.py.
Доказательство и соглашение о действии группы даны в docs/layer_support.md.
Нужна только стандартная библиотека. Сумма по типам перестановок
проверяется прямым перебором при m=3.
"""

from collections import Counter
from functools import lru_cache
from itertools import combinations, permutations, product
from math import factorial


@lru_cache(maxsize=2)
def latin_squares(m):
    """Перечисляет квадраты как множества троек номеров слоёв в трёх частях."""
    rows = tuple(permutations(range(m)))
    used = [set() for _ in range(m)]

    def extend(i, points):
        if i == m:
            yield frozenset(points)
            return
        for row in rows:
            if any(k in used[j] for j, k in enumerate(row)):
                continue
            for j, k in enumerate(row):
                used[j].add(k)
            yield from extend(i + 1, points + [(i, m + j, 2 * m + k) for j, k in enumerate(row)])
            for j, k in enumerate(row):
                used[j].remove(k)

    return tuple(extend(0, []))


def image(square, perm):
    """Переименовывает все слои, сохраняя порядок частей в записи тройки."""
    return frozenset(tuple(sorted((perm[a], perm[b], perm[c]))) for a, b, c in square)


def power(perm, exponent):
    """Возвращает перестановку слоёв в заданной положительной степени."""
    result = perm
    for _ in range(1, exponent):
        result = tuple(perm[j] for j in result)
    return result


def _action(m, cycles, period):
    """Считает перестановки с заданным действием на частях и выбирает одну из них."""
    rows = factorial(m)
    perm = []
    count = 1
    for length in cycles:
        r, rem = divmod(period, length)
        if rem or m % r:
            return 0, ()
        count *= rows**length // (r ** (m // r) * factorial(m // r))
        # Первые length−1 стрелок сохраняют позицию, последняя сдвигает r-циклы.
        start = len(perm)
        perm.extend(range(start + m, start + length * m))
        perm.extend(start + i - i % r + (i + 1) % r for i in range(m))
    return count, tuple(perm)


@lru_cache(maxsize=32)
def fixed_squares(perm):
    """Считает квадраты, неподвижные при perm, по точному покрытию орбит пар."""
    m = len(perm) // 3
    ident = perm == tuple(range(3 * m))

    def orbit(values):
        """Орбита пары или тройки слоёв."""
        result = set()
        while values not in result:
            result.add(values)
            values = tuple(sorted(perm[v] for v in values))
        return result

    pairs = {}
    columns = []
    for pair in combinations(range(3 * m), 2):
        if pair[0] // m == pair[1] // m or pair in pairs:
            continue
        pos = 1 << len(columns)
        columns.append([])
        for p in orbit(pair):
            pairs[p] = pos

    covered = set()
    for i, j, k in product(range(m), repeat=3):
        # Для тождества нормируем первую строку и первый столбец.
        if ident and ((i == 0 and j != k) or (j == 0 and i != k)):
            continue
        triple = (i, m + j, 2 * m + k)
        if triple in covered:
            continue
        group = orbit(triple)
        covered.update(group)
        points = {p for t in group for p in combinations(t, 2)}
        if len(points) != 3 * len(group):
            continue
        mask = 0
        for p in points:
            mask |= pairs[p]
        # Разные орбиты одинакового покрытия сохраняются с кратностями.
        for index, col in enumerate(columns):
            if (mask >> index) & 1:
                col.append(mask)

    @lru_cache(maxsize=50000)
    def visit(remaining):
        """Закрывает первую свободную орбиту пар всеми допустимыми способами."""
        if not remaining:
            return 1
        pos = (remaining & -remaining).bit_length() - 1
        return sum(visit(remaining ^ u) for u in columns[pos] if u & remaining == u)

    ans = visit((1 << len(columns)) - 1)
    return ans * factorial(m) * factorial(m - 1) if ident else ans


@lru_cache(maxsize=8)
def latin_count(m):
    """Считает все квадраты построчно, объединяя состояния с перестановками столбцов."""
    allbits = (1 << m) - 1

    @lru_cache(maxsize=50000)
    def count(remaining):
        """Число продолжений по маскам доступных символов в каждом столбце."""
        if remaining[0].bit_count() <= 1:
            return 1
        nxt = [0] * m

        def extend(i, free):
            if i == m:
                return count(tuple(sorted(nxt)))
            todo = free & remaining[i]
            n = 0
            while todo:
                bit = todo & -todo
                todo -= bit
                nxt[i] = remaining[i] - bit
                n += extend(i + 1, free - bit)
            return n

        return extend(0, allbits)

    ans = count(tuple(sorted(allbits ^ (1 << i) for i in range(m))))
    return ans * factorial(m)


def contributions(m):
    """Слагаемые Бёрнсайда по типу действия на частях и общему периоду слоёв."""
    for cycles, mult in (((1, 1, 1), 1), ((1, 2), 3), ((3,), 2)):
        for period in range(1, 3 * m + 1):
            count, perm = _action(m, cycles, period)
            if not count:
                continue
            fixed = 1
            for length, repeats in Counter(cycles).items():
                action = power(perm, length)
                value = latin_count(m) if action == tuple(range(3 * m)) else fixed_squares(action)
                fixed *= value**repeats
            yield cycles, period, mult * count, fixed


def counts(m):
    """Число размеченных соединений и классов при фиксированных номерах в каждом слое."""
    sym = 6 * factorial(m) ** 3
    rows = 2**m * factorial(m)
    labelled = factorial(3 * m) // sym * latin_count(m) ** 3 * rows ** (3 * m)
    total = sum(count * fixed * rows ** (3 * m // p) for _, p, count, fixed in contributions(m))
    classes, remainder = divmod(total, sym)
    if remainder:
        raise ValueError("Нецелое число орбит")
    return labelled, classes


def direct_three():
    """Проверяет m=3 прямым действием всех 1296 перестановок на тройках квадратов."""
    squares = latin_squares(3)
    orders = tuple(permutations(range(3)))
    triples = tuple(product(range(len(squares)), repeat=3))
    total = 0
    for parts in orders:
        for maps in product(orders, repeat=3):
            perm = tuple(3 * parts[i] + maps[i][j] for i, j in product(range(3), repeat=2))
            # Явные орбиты слоёв. Обход с разными длинами не фиксирует соединений.
            unseen = set(range(9))
            lengths = []
            while unseen:
                a = min(unseen)
                t = 0
                while a in unseen:
                    unseen.remove(a)
                    a = perm[a]
                    t += 1
                lengths.append(t)
            if len(set(lengths)) > 1:
                continue
            action = tuple(squares.index(image(t, perm)) for t in squares)
            fixed = sum(all(action[s[i]] == s[parts[i]] for i in range(3)) for s in triples)
            total += fixed * 48 ** len(lengths)
    classes, rem = divmod(total, 1296)
    if rem:
        raise ValueError("Нецелое число орбит при прямом переборе")
    return classes


def main():
    """Сравнивает независимые суммы и печатает воспроизводимые слагаемые."""
    print("m,cycles,period,permutations,fixed_triples")
    for m in range(3, 8):
        for cycles, p, count, fixed in contributions(m):
            print(m, "+".join(map(str, cycles)), p, count, fixed, sep=",")
        labelled, classes = counts(m)
        if m == 3 and direct_three() != classes:
            raise ValueError("Разные результаты двух вычислений")
        print("m", m, "квадратов", latin_count(m), "размеченных", labelled, "классов", classes)


if __name__ == "__main__":
    main()
