"""Оптимальные кубические колёса на 34, 36 и 38 вершинах.

Исходные графы из приложения B к работе M. V. Prizmic, arXiv:2612.04745.
Выбор гамильтоновых циклов, переход к хордам и подсчёт классов выполнены здесь.
Другие источники и дополнение о порядках от 16 до 70 приведены в docs/wheel36.md.
"""

from collections import Counter, deque

# graph6, по одному исходному графу на размер.
GRAPHS = {
    34: "asCGO?D?OA???@O@??`????C?Oq?O???CA???_A??A?_@@?@?GO?C?????C@?C?@?G??G??@`?_?????C?GC???@A???AAG",
    36: "cs?GoO??GH?C@???_?P????C??O?????C@?E???_?AOA??@??@????C_AC?O?_AG"
    "?_??O?@??????_I?@A?@?C????P??@???O?PC@???O",
    38: "esP??CA?_??@?A?AAG?_??O??@??B??????P??AO??A?c?_??@????a@???GOC??"
    "???A?_???G@???O???CG?O??_???G_H?g????__A????c??_??A?CO?",
}

# Числа неупорядоченных пар на расстояниях 1–4, гамильтоновых циклов и классов.
EXPECTED = {
    34: ((51, 102, 204, 204), 118, 59),
    36: ((54, 108, 210, 258), 192, 28),
    38: ((57, 114, 228, 304), 216, 27),
}


def decode(n):
    """Читает младший формат graph6, где порядок помещается в первый символ."""
    code = GRAPHS[n]
    if (
        not code
        or not all(63 <= ord(c) <= 126 for c in code)
        or ord(code[0]) - 63 != n
        or len(code) != 1 + (n * (n - 1) + 11) // 12
    ):
        raise ValueError(f"Неверная длина или порядок graph6 для N={n}")
    bits = iter("".join(f"{ord(c) - 63:06b}" for c in code[1:]))
    graph = [set() for _ in range(n)]
    for j in range(n):
        for i in range(j):
            if next(bits) == "1":
                graph[i].add(j)
                graph[j].add(i)
    if "1" in bits or any(len(row) != 3 for row in graph):
        raise ValueError(f"Некорректное дополнение битов или степень при N={n}")
    return graph


def matchings(graph, free):
    """Перебирает совершенные паросочетания, выбирая партнёра первой свободной вершины."""
    if not free:
        yield ()
        return
    u = min(free)
    for v in sorted(graph[u] & free):
        for tail in matchings(graph, free - {u, v}):
            yield ((u, v),) + tail


def wheels(graph):
    """Оставляет паросочетания, после удаления которых остаётся один цикл."""
    n = len(graph)
    for edges in matchings(graph, set(range(n))):
        remaining = [row.copy() for row in graph]
        for u, v in edges:
            remaining[u].remove(v)
            remaining[v].remove(u)
        order = [0, min(remaining[0])]
        while True:
            (nxt,) = remaining[order[-1]] - {order[-2]}
            if nxt == 0:
                break
            order.append(nxt)
        if len(order) == n:
            pos = {v: i for i, v in enumerate(order)}
            chords = tuple(sorted(tuple(sorted((pos[u], pos[v]))) for u, v in edges))
            yield tuple(order), chords


def canonical(n, chords):
    """Находит наименьший список хорд при всех поворотах и отражениях цикла."""
    return min(
        tuple(sorted(tuple(sorted(((a + s * u) % n, (a + s * v) % n))) for u, v in chords))
        for a in range(n)
        for s in (-1, 1)
    )


def distances(graph):
    """Считает неупорядоченные пары по расстояниям поиском в ширину из каждой вершины."""
    counts = Counter()
    for start in range(len(graph)):
        dist = {start: 0}
        queue = deque([start])
        while queue:
            u = queue.popleft()
            for v in graph[u]:
                if v not in dist:
                    dist[v] = dist[u] + 1
                    queue.append(v)
        if len(dist) != len(graph):
            raise ValueError("Граф несвязен")
        counts.update(dist[v] for v in range(start + 1, len(graph)))
    return tuple(counts[i] for i in range(1, max(counts) + 1))


def verify(n):
    """Проверяет все найденные представления исходного графа и возвращает сводку."""
    graph = decode(n)
    profile = distances(graph)
    examples = sorted(wheels(graph))
    classes = Counter()
    for order, chords in examples:
        if sorted(order) != list(range(n)):
            raise ValueError("Нарушена нумерация по гамильтонову циклу")
        wheel = [{(i - 1) % n, (i + 1) % n} for i in range(n)]
        for i, j in chords:
            wheel[i].add(j)
            wheel[j].add(i)
        if any({order[j] for j in wheel[i]} != graph[order[i]] for i in range(n)):
            raise ValueError("Цикл и хорды не восстанавливают исходный граф")
        classes[canonical(n, chords)] += 1
    if (profile, len(examples), len(classes)) != EXPECTED[n]:
        raise ArithmeticError(f"Результат не совпал при N={n}")
    if not 1 + 3 + 6 + 12 < n or len(profile) != 4:
        raise ArithmeticError("Не подтверждён точный минимум четыре")
    order, chords = examples[0]
    return dict(
        n=n,
        distances=profile,
        wiener=sum(d * c for d, c in enumerate(profile, 1)),
        cycles=len(examples),
        classes=len(classes),
        multiplicities=dict(Counter(classes.values())),
        order=order,
        chords=chords,
    )


def wheel(n, chords):
    """Восстанавливает цикл с совершенным паросочетанием и отвергает недопустимые рёбра."""
    graph = [{(i - 1) % n, (i + 1) % n} for i in range(n)]
    for i, j in chords:
        if not (0 <= i < n and 0 <= j < n) or i == j or j in graph[i]:
            raise ValueError("Недопустимая хорда")
        graph[i].add(j)
        graph[j].add(i)
    if any(len(row) != 3 for row in graph):
        raise ValueError("Нарушена кубичность")
    return graph


def subclasses():
    """Перебирает все кубические колёса на 36 вершинах с хордами одной длины."""
    n = 36
    counts, records, rings = {}, {}, []
    for step in range(2, n // 2 + 1):
        possible = [{(i + step) % n, (i - step) % n} for i in range(n)]
        diameters = Counter(
            len(distances(wheel(n, chords))) for chords in matchings(possible, set(range(n)))
        )
        if diameters:
            counts[step] = sum(diameters.values())
            records[step] = min(diameters)
        if step % 2:
            chords = [(i, (i + step) % n) for i in range(0, n, 2)]
            rings.append(len(distances(wheel(n, chords))))
    if min(records.values()) != 5 or min(rings) != 6:
        raise ArithmeticError("Не подтверждена строгая цепочка")
    return dict(counts=counts, minima=records, rings=rings)


def afy():
    """Восстанавливает граф порядка 70 по списку смежности Алегре, Фиола и Йебры."""
    graph = [set() for _ in range(70)]

    def edge(u, v):
        graph[u].add(v)
        graph[v].add(u)

    for i in range(7):
        for j in range(3):
            c = 10 * i + j + 1
            for v in (10 * i, c + 3, c + 6):
                edge(c, v)
            for sign in (-1, 1):
                edge(c + 3, 10 * ((i + sign * 2**j) % 7) + 7 + (j + 1) % 3)
    # D_i = 10i, C_ij = 10i + 1+j, A_ij = 10i + 4+j, B_ij = 10i + 7+j.
    order = (
        0,
        1,
        4,
        18,
        12,
        10,
        11,
        14,
        8,
        2,
        5,
        29,
        23,
        20,
        21,
        24,
        38,
        44,
        41,
        40,
        43,
        49,
        25,
        22,
        28,
        34,
        31,
        37,
        6,
        47,
        16,
        13,
        19,
        65,
        62,
        68,
        54,
        48,
        42,
        45,
        69,
        15,
        39,
        33,
        30,
        32,
        35,
        59,
        53,
        50,
        51,
        57,
        26,
        67,
        36,
        7,
        46,
        17,
        56,
        27,
        66,
        63,
        60,
        61,
        64,
        58,
        52,
        55,
        9,
        3,
    )
    if sorted(order) != list(range(70)) or any(order[i - 1] not in graph[v] for i, v in enumerate(order)):
        raise ArithmeticError("Недопустимый обход AFY")
    pos = {v: i for i, v in enumerate(order)}
    return tuple(sorted((i, pos[x]) for i, v in enumerate(order) for x in graph[v] if 1 < pos[x] - i < 69))


def shorten(chords, a, b):
    """Удаляет две вершины цикла и спаривает их бывших партнёров, если они остались."""
    mate = {i: j for u, v in chords for i, j in ((u, v), (v, u))}
    x, y = mate.pop(a), mate.pop(b)
    if x != b:
        mate[x], mate[y] = y, x
    rank = {v: i for i, v in enumerate(sorted(mate))}
    return tuple(sorted((rank[u], rank[v]) for u, v in mate.items() if u < v))


def starts():
    """Воспроизводит конечные затравки GRE без импорта движка и без загрузки базы."""
    result = {
        16: ((0, 10), (1, 12), (2, 6), (3, 13), (4, 9), (5, 14), (7, 11), (8, 15)),
        18: ((0, 6), (1, 12), (2, 9), (3, 15), (4, 10), (5, 14), (7, 16), (8, 13), (11, 17)),
        20: ((0, 7), (1, 11), (2, 15), (3, 19), (4, 9), (5, 12), (6, 16), (8, 14), (10, 17), (13, 18)),
        70: afy(),
    }
    for n in GRAPHS:
        result[n] = min(wheels(decode(n)))[1]
    periods = {
        56: (10, 26, 46, 30),
        58: (
            42,
            19,
            36,
            47,
            29,
            10,
            49,
            20,
            32,
            22,
            35,
            26,
            11,
            16,
            29,
            48,
            23,
            29,
            36,
            9,
            39,
            11,
            31,
            47,
            27,
            22,
            9,
            38,
            49,
        ),
        60: (6, 38, 26, 42, 13, 18, 54, 47, 34, 22),
        62: (
            31,
            18,
            8,
            45,
            31,
            19,
            54,
            45,
            8,
            19,
            54,
            31,
            11,
            48,
            42,
            31,
            54,
            17,
            8,
            44,
            33,
            17,
            29,
            51,
            43,
            20,
            54,
            31,
            43,
            8,
            14,
        ),
        64: (24, 49, 15, 8, 40, 25, 55, 8, 40, 17, 47, 56, 24, 9, 39, 56),
    }
    for n, word in periods.items():
        edges = [tuple(sorted((i, (i + word[i % len(word)]) % n))) for i in range(n)]
        if any(c != 2 for c in Counter(edges).values()):
            raise ArithmeticError("Сдвиги не образуют инволюцию")
        result[n] = tuple(sorted(set(edges)))
    for n, drops in (
        (34, ((12, 20), (15, 21), (0, 12), (19, 20), (14, 19), (16, 17))),
        (56, ((1, 29), (16, 47), (7, 32), (19, 47), (8, 35), (25, 34), (24, 25), (17, 33))),
        (70, ((1, 55), (5, 55))),
    ):
        for a, b in drops:
            result[n - 2] = shorten(result[n], a, b)
            n -= 2
    for n in range(16, 72, 2):
        diameter = len(distances(wheel(n, result[n])))
        expected = 3 + (n > 20) + (n > 38) + (n in (66, 68))
        if diameter != expected:
            raise ArithmeticError(f"Неверный диаметр при N={n}")
    return result


if __name__ == "__main__":
    for size in GRAPHS:
        print(verify(size))
    print(subclasses())
    for size, edges in sorted(starts().items()):
        print(size, distances(wheel(size, edges)))
