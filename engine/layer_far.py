"""Опора диаметра три при числе полных слоёв до предельного. См. docs/layer_far.md."""


def limit(n):
    """Максимальное W при диаметре опоры три и диаметре цилиндра не больше пяти.

    @param n Число вершин полного слоя, не менее четырёх.
    """
    if n < 4:
        raise ValueError("Для конструкции требуется N ≥ 4")
    return 6 if n == 4 else n * n // 4 + 3 - n % 2


def support(n, w):
    """Строит N-регулярный мультиграф слоёв или возвращает None вне предельной серии.

    @param n Число вершин полного слоя.
    @param w Число слоёв.
    @return Кортеж внешних рёбер в нумерации слоёв с нуля, с повторением кратностей.
    """
    if n < 4 or n * w % 2:
        return None
    maximum = limit(n)
    if w != maximum and not 2 * n < w < maximum:
        return None
    m, odd = divmod(n, 2)
    a = 2 if n == 4 else m + 1
    # Слои 0 и 1 не имеют общих соседей. Следующие две группы образуют полный стык.
    left = range(2, 2 + a)
    right = range(2 + a, 2 + 2 * a)
    edges = [(s, t) for s in left for t in right]
    ports = [[], []]
    for root, group in enumerate((left, right)):
        for i, v in enumerate(group):
            count = 1 if i < 2 * a - n else 2
            edges.extend([(root, v)] * count)
            ports[root].extend([v] * (n - a - count))
    if odd:
        edges.append((ports[0].pop(0), ports[1].pop(0)))

    # Оставляем начало доски в порядке строк. Если клеток меньше, чем при
    # предельном W, напрямую соединяем оставшиеся свободные концы двух групп.
    rest = range(2 + 2 * a, w)
    width = m + 1 if odd else m - 1
    size = len(rest)
    edges.extend(zip(ports[0][size:], ports[1][size:], strict=True))
    needed = [n - 2] * size
    for i, (v, s, t) in enumerate(zip(rest, ports[0][:size], ports[1][:size], strict=True)):
        edges.extend(((s, v), (t, v)))
        for earlier in (range(i - i % width, i), range(i % width, i, width)):
            for j in earlier:
                edges.append((rest[j], v))
                needed[j] -= 1
                needed[i] -= 1

    # Одинаковые индексы идут подряд. Разность позиций в полсписка исключает петлю.
    ends = [v for v, degree in zip(rest, needed, strict=True) for _ in range(degree)]
    half = len(ends) // 2
    if len(ends) % 2 or any(d < 0 or d > half for d in needed):
        raise ValueError("Несовместимые остаточные степени опоры")
    edges.extend(zip(ends[:half], ends[half:], strict=True))
    return tuple(edges)
