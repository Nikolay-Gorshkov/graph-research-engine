"""Независимый перебор дефектов G и T′ по параллельным классам."""

from itertools import combinations
from math import comb


def _check(q, fixed, min_qg, min_scaled_t):
    # Точки нумеруются индексом x*q+y. Классы заданы уровнями y-bx и x.
    points = range(q * q)
    classes = [[(y - b * x) % q for x in range(q) for y in range(q)] for b in range(q)]
    classes.append([p // q for p in points])
    remaining = [p for p in points if p not in fixed]
    take = q - len(fixed)
    tested = skipped = 0
    smallest_qg = smallest_scaled_t = q**4
    joint = {True: q**4, False: q**4}
    for extra in combinations(remaining, take):
        subset = fixed + extra
        empty, pairs, largest = [], [], []
        for projection in classes:
            sizes = [0] * q
            for p in subset:
                sizes[projection[p]] += 1
            if q in sizes:
                skipped += 1
                break
            empty.append(sizes.count(0))
            pairs.append(sum(n * (n - 1) // 2 for n in sizes))
            largest.append(max(sizes))
        else:
            assert sum(pairs) == comb(q, 2)
            total = sum(empty)
            excess = sum(max(e - 1, 0) for e in empty)
            # Знаменатели для G и T′ соответственно q и q(q−1).
            qgs = [q * (total - e - (q - 1)) + 2 * p for e, p in zip(empty, pairs)]
            assert min(qgs) >= min_qg, (subset, empty, pairs, qgs)
            smallest_qg = min(smallest_qg, min(qgs))
            for j, (e, p) in enumerate(zip(empty, pairs)):
                scaled_t = q * (q - 1) * (excess - max(e - 1, 0)) + 2 * (q - 2) * p
                assert scaled_t >= min_scaled_t, (subset, j, empty, pairs, scaled_t)
                smallest_scaled_t = min(smallest_scaled_t, scaled_t)
                if q == 5:
                    # Отдельно выбираем исключённое направление i для G.
                    # Наличие четвёрки проверяем только в направлении j для T′.
                    four = largest[j] == 4
                    for i, qg in enumerate(qgs):
                        value = 2 * qg + scaled_t  # 20(G/2 + T′)
                        assert value >= (60 if four else 64), (subset, i, j, four, value)
                        joint[four] = min(joint[four], value)
                tested += 1
    assert skipped == (0 if fixed else q * (q + 1))
    assert tested == (comb(len(remaining), take) - skipped) * (q + 1)
    return smallest_qg, smallest_scaled_t, joint if q == 5 else None


def test_order_four():
    # В F₄ используем двоичную запись по базису 1,t с t²=t+1.
    mul = ((0, 0, 0, 0), (0, 1, 2, 3), (0, 2, 3, 1), (0, 3, 1, 2))
    lines = [[(p % 4) ^ row[p // 4] for p in range(16)] for row in mul]
    lines.append([p // 4 for p in range(16)])
    checked = 0
    for subset in combinations(range(16), 4):
        sizes = [[sum(axis[p] == i for p in subset) for i in range(4)] for axis in lines]
        if any(4 in group for group in sizes):
            continue
        empty = [group.count(0) for group in sizes]
        for i, group in enumerate(sizes):
            twice_g = 2 * (sum(empty) - empty[i] - 3) + sum(comb(n, 2) for n in group)
            assert twice_g >= 3
            for j in range(5):
                if i == j:
                    continue
                r = sum(max(e - 1, 0) for d, e in enumerate(empty) if d != j)
                assert twice_g + 2 * r >= (3 if 3 in sizes[j] else 5)
                checked += 1
    assert checked == (comb(16, 4) - 20) * 5 * 4


def test_order_five():
    assert _check(5, (), 12, 36) == (12, 36, {True: 60, False: 64})


def test_order_seven():
    # Любое множество вне одной прямой содержит три неколлинеарные точки.
    # Обратимое аффинное преобразование переводит их в (0,0), (1,0),
    # (0,1) и переставляет направления, которые здесь проверяются все.
    result = _check(7, (0, 7, 1), 7 * (7 - 3), 7 * 6 * (7 - 4))
    assert result == (30, 150, None)
