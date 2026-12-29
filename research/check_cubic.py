"""Проверка кубических колёс от 134 вершин, запуск через python -m research.check_cubic."""

import argparse
import hashlib
from collections import Counter

from research.wheel36 import distances, periodic, wheel

# Периоды сдвигов в порядке обхода гамильтонова цикла.
PERIODS = {
    192: (156, 17, 175, 96, 87, 66, 114, 126, 78, 180, 149, 105, 36, 12, 96, 43),
    196: (118, 22, 53, 33, 146, 91, 78, 158, 163, 174, 50, 38, 105, 143),
    200: (
        77,
        100,
        123,
        140,
        87,
        166,
        100,
        112,
        89,
        40,
        155,
        100,
        130,
        60,
        100,
        45,
        113,
        70,
        60,
        88,
        100,
        34,
        111,
        140,
        160,
    ),
    208: (
        27,
        181,
        192,
        120,
        104,
        172,
        198,
        138,
        42,
        160,
        33,
        61,
        16,
        48,
        160,
        70,
        191,
        175,
        48,
        88,
        147,
        36,
        10,
        104,
        166,
        17,
    ),
}

# Начало гамильтонова цикла в нумерации исходного графа и контрольные суммы
# отсортированных троек соседей из опубликованных списков смежности, см. docs/wheel36.md.
PREFIX = {
    196: (0, 86, 144, 82, 68, 51, 15, 38, 127, 114, 163, 176, 194, 106),
    200: (
        0,
        80,
        75,
        195,
        168,
        48,
        93,
        13,
        133,
        144,
        24,
        104,
        59,
        19,
        99,
        54,
        174,
        181,
        193,
        73,
        118,
        38,
        158,
        149,
        135,
    ),
    208: (
        0,
        15,
        31,
        47,
        203,
        187,
        172,
        156,
        52,
        68,
        84,
        131,
        115,
        99,
        83,
        130,
        114,
        98,
        71,
        55,
        159,
        175,
        190,
        206,
        34,
        18,
    ),
}
DIGEST = {
    196: "8e8adb1440358e5a233a944c4c0907594e91cf4f9443e1de7d3565bca34360a7",
    200: "ff28ca88fbd1d2648be77c03f8d657314efcd686f1f74dc1db0f71a55ab12d30",
    208: "4f8a0f7b9128deab004b66f42b0c0a0e8ccf997127a368fa4fdd45d0552ff3aa",
}


def _translate(n, v, block):
    """Переносит вершину первого блока цикла в указанный блок автоморфизмом."""
    if n == 196:
        return 14 * (v // 14) + (((v + 8 * block) % 14) ^ (block % 2))
    if n == 200:
        return 40 * (v // 40) + 5 * ((v // 5 + 3 * block) % 8) + ((-1) ** block * v) % 5
    if n == 208:
        return 16 * (v // 16) + (v + 2 * block) % 16
    raise ValueError("Нет исходной нумерации для этого порядка")


def seven(n):
    """Проверяет перестановку, смежность в исходной нумерации и диаметр в нумерации цикла."""
    chords = periodic(n, PERIODS[n])
    graph = wheel(n, chords)
    if n in PREFIX:
        cycle = [_translate(n, v, i) for i in range(n // len(PREFIX[n])) for v in PREFIX[n]]
        if sorted(cycle) != list(range(n)):
            raise ArithmeticError("Цикл содержит повторение или пропуск")
        rows = [None] * n
        for i, u in enumerate(cycle):
            rows[u] = bytes(sorted(cycle[v] for v in graph[i]))
        if hashlib.sha256(b"".join(rows)).hexdigest() != DIGEST[n]:
            raise ArithmeticError("Нарушена смежность исходного графа")
    if n <= 190 or len(distances(graph)) != 7:
        raise ArithmeticError("Нет совпадения с нижней границей Мура")
    return chords


def growth(n, chords):
    """Вычисляет диаметр битовыми множествами всех источников и проверяет обхват.

    В кубическом графе рост до радиуса t как в дереве исключает циклы длины
    до 2t. Цикл длины 2t+1 тогда даёт смежные вершины на одном слое t от
    противоположной вершины. Эта проверка касается только жадной конструкции.
    """
    graph = wheel(n, chords)
    r = min(6, n.bit_length() - 4)
    t = (r + 1) // 2
    reach = [1 << i for i in range(n)]
    full = (1 << n) - 1
    for d in range(1, 2 * (n // 2 - 1).bit_length() + 6):
        prev = reach
        reach = [prev[i] | prev[u] | prev[v] | prev[w] for i, (u, v, w) in enumerate(graph)]
        if d == t:
            if any(row.bit_count() != 1 + 3 * ((1 << t) - 1) for row in reach):
                raise ArithmeticError(f"N={n}, нарушен рост шара на глубине {t}")
            if r % 2 == 0:
                layer = [row ^ old for row, old in zip(reach, prev, strict=True)]
                if any(layer[i] & layer[j] for i in range(n) for j in graph[i] if i < j):
                    raise ArithmeticError(f"N={n}, найден цикл длины {2 * t + 1}")
        if all(row == full for row in reach):
            return d
    raise ArithmeticError(f"N={n}, диаметр выше теоретического предела")


def previous(n):
    """Воспроизводит старт версии 8830210 на чётных порядках от 134."""
    if n < 282:
        # У однородного хордального кольца достаточно BFS от одной вершины.
        best = n // 4 + 1
        for step in range(3, n - 1, 2):
            dist = [-1] * n
            dist[0] = 0
            queue = [0]
            for u in queue:
                delta = -step if u % 2 else step
                for v in ((u - 1) % n, (u + 1) % n, (u + delta) % n):
                    if dist[v] < 0:
                        dist[v] = dist[u] + 1
                        queue.append(v)
            best = min(best, max(dist))
        return best
    from engine import _native

    m = n // 2
    t = m - int(m % 2 == 0)
    target = [2 * i % t for i in range(m)]
    target[0], target[t - 1] = t - 2, t % m
    chords = [tuple(sorted((2 * i, 2 * j + 1))) for i, j in enumerate(target)]
    return _native.search(n, 3, 1, 0, chords, [], 0, 0, 0, 1)["diameter"]


def main():
    """Проверяет четыре точных старта, при --full также все большие старты текущего ядра."""
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--full", action="store_true", help="проверить чётные N от 134 до 4096")
    args = parser.parse_args()
    exact = {n: seven(n) for n in PERIODS}
    print("P(N, 3) = 7 при N =", *exact)
    if args.full:
        from engine import _native

        histogram, gain = Counter(), Counter()
        for n in range(134, 4097, 2):
            result = _native.search(n, 3, 1, 0, [], [], 0, 0, 0, 1)
            chords = tuple(result["chords"])
            d = 7 if n in exact else growth(n, chords)
            if (n in exact and chords != exact[n]) or d != result["diameter"] or result["steps"]:
                raise ArithmeticError(f"Расхождение с ядром при N={n}")
            histogram[d - (n - 1).bit_length()] += 1
            gain[previous(n) - d] += 1
        print("D − ceil(log₂ N), частоты", sorted(histogram.items()))
        print("Уменьшение D относительно 8830210, частоты", sorted(gain.items()))


if __name__ == "__main__":
    main()
