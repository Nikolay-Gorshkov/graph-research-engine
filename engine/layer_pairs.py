"""Цилиндры с основанием K_N без паросочетания, см. docs/layer_pairs.md."""

from math import isqrt

from .verify import rebuild


def _grid(n, w):
    """Находит ширину прямоугольника, требующего не более N переходов из слоя."""
    if w % 2 == 0:
        cells = w // 2
        for width in range(isqrt(cells), 2, -1):
            height, rem = divmod(cells, width)
            if 2 * (width + height - 2) > n:
                break
            if not rem:
                return width
    return None


def applies(n, k, w, l):
    """Проверяет область конструкций с диаметром четыре или пять.

    @param n Число вершин в слое.
    @param k Внутренняя степень.
    @param w Число слоёв.
    @param l Внешняя степень.
    """
    return (
        n >= 6
        and n % 2 == 0
        and k == n - 2
        and l == 1
        and n // 2 + 1 < w
        and (w <= 2 * n or _grid(n, w) is not None)
    )


def construct(n, w, h):
    """Назначает каждой паре несоседей две связи, не меняя заданных хорд.

    @param n Чётное число вершин в слое, не меньше шести.
    @param w Число слоёв в области applies.
    @param h Хорды колеса степени N−2.
    @return Внешнее паросочетание в сквозной нумерации.
    """
    if not applies(n, n - 2, w, 1):
        raise ValueError("Параметры вне области конструкции для K_N без паросочетания")
    adj = rebuild(n, n - 2, 1, 0, h)
    pairs = [(i, j) for i in range(n) for j in range(i + 1, n) if j not in adj[i]]
    remaining = [iter(pairs) for _ in range(w)]
    edges = []

    def take(a):
        """Выбирает очередную пару несоседей слоя a."""
        i, j = next(remaining[a])
        return a * n + i, a * n + j

    def double(a, b):
        """Связывает две пары несоседей двумя переходами."""
        edges.extend(zip(take(a), take(b), strict=True))

    half = n // 2
    if w <= n + 1:
        # Шаги 1..r на цикле слоёв задают одиночные переходы.
        r = w - 1 - half
        for step in range(1, r + 1):
            ports = [take(a) for a in range(w)]
            for a in range(w):
                edges.append((ports[a][0], ports[(a + step) % w][1]))
        for a in range(w):
            for b in range(a + r + 1, min(w, a + w - r)):
                double(a, b)
    elif 2 * w <= 3 * n:
        # Три части размеров N/2, N/2, W−N. Каждый сдвиг задаёт паросочетание
        # первых двух частей. Третий слой превращает его рёбра в треугольники.
        for a in range(half):
            for j in range(half):
                b = half + j
                c = n + (j - a) % half
                if c >= w:
                    double(a, b)
                    continue
                x, y = take(a)
                u, v = take(b)
                z, t = take(c)
                edges.extend(((x, u), (y, z), (v, t)))
    elif w < 2 * n:
        # Смещения −N/2,…,−1,+1,…,+N/2. Два последовательных
        # смещения ведут в смежные слои, включая центральную пару.
        ports = [v for pair in pairs for v in pair]
        for a in range(w):
            for step in range(1, half + 1):
                b = (a + step) % w
                edges.append((a * n + ports[half + step - 1], b * n + ports[half - step]))
    elif w == 2 * n:
        # На K_{N,N} назначаем в слоях каждой части N−1 попарно непересекающихся
        # совершенных паросочетаний меток противоположной части. Одно повторяем.
        rows = []
        for a in range(w):
            row = [0] * n
            t = a % (n - 1)
            row[-1], row[t] = take(a)
            for i in range(1, half):
                row[(t - i) % (n - 1)], row[(t + i) % (n - 1)] = take(a)
            rows.append(row)
        for a in range(n):
            for b in range(n):
                edges.append((rows[a][b], rows[n + b][a]))
    else:
        # По два слоя в каждой клетке. В строке и столбце пары переходов
        # назначаются двум разным клеткам, соединённым ходом ладьи.
        width = _grid(n, w)
        height = w // (2 * width)
        rows = []
        for a in range(w):
            row = {}
            i, j = divmod(a // 2, width)
            horizontal = [i * width + x for x in range(width) if x != j]
            vertical = [y * width + j for y in range(height) if y != i]
            for cells in (horizontal, vertical):
                for pos, cell in enumerate(cells):
                    row[2 * cells[pos - 1] + 1], row[2 * cell] = take(a)
            rows.append(row)
        for a, row in enumerate(rows):
            for b, x in row.items():
                if a < b:
                    edges.append((x, rows[b][a]))
        for a in range(0, w, 2):
            for _ in range(half - width - height + 2):
                double(a, a + 1)
    return tuple(edges)
