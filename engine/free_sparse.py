"""Один явный цилиндр с перестановками концов межслойных рёбер.

При L<W−1 распределяем концы равномерно по циклическим расстояниям
между слоями. При L≥W−1 накладываем полные паросочетания и, если нужно,
один дополнительный неполный обход. В обоих случаях множитель, обратимый
по модулю числа концов, разносит соседние концы на противоположной стороне.
Диаметр конкретного свидетеля проверяет вызывающая сторона.
"""

from math import gcd, isqrt

from .free_model import Spec


def _unit(a: int, n: int) -> int:
    """Первое число ≥ a, обратимое по модулю n."""
    while gcd(a, n) != 1:
        a += 1
    return a


def _wheel(n: int, k: int, sparse: bool) -> list[tuple[int, int]]:
    """Цикл с длинными хордами. При нечётной степени нужен ещё один фактор."""
    result = [(x, (x + 1) % n) for x in range(n)]
    if k == 3 and n >= 10:
        # Две половины соединены биекцией. Она фиксирует локальный нуль,
        # поэтому не использует ни одно из двух рёбер цикла между половинами.
        half = n // 2
        h = _unit(n // 5, half)
        result.extend((x, half + x * h % half) for x in range(half))
        return result

    # Перебираем необходимые длины по кругу от масштаба √N в [2, (N−1)/2].
    # Для полных переходов округляем стартовую длину вверх до чётной.
    start = isqrt(n)
    if not sparse:
        start += start % 2
    for i in range(k // 2 - 1):
        step = 2 + (start - 2 + i) % ((n - 1) // 2 - 1)
        result.extend((x, (x + step) % n) for x in range(n))
    if k % 2:
        result.extend((x, x + n // 2) for x in range(n // 2))
    return result


def _ports(n: int, w: int, l: int) -> list[list[int]]:
    """Концы по смещениям, ровно L различных смещений у каждой вершины.

    Каждая пара d, −d встречается подряд. Для нечётного W число NL чётно.
    Для чётного W помещаем одиночное W/2 в начало или конец периода так,
    чтобы последний неполный период не разрезал пару. Тогда списки при
    противоположных смещениях имеют одинаковую длину.
    """
    pairs = (w - 1) // 2
    h = _unit(isqrt(w), pairs)
    offsets = []
    for i in range(pairs):
        d = 1 + h * i % pairs
        offsets.extend((d, w - d))
    if w % 2 == 0:
        offsets.insert(0 if n * l % (w - 1) % 2 else len(offsets), w // 2)
    ports = [[] for _ in range(w)]
    for i in range(n * l):
        ports[offsets[i % (w - 1)]].append(i // l)
    return ports


def edges(p: Spec) -> list[tuple[int, int]] | None:
    """Построить все рёбра одного цилиндра без поиска и оценки диаметров."""
    if p.stage != 2:
        return None
    n, k, w, l = p.n, p.k, p.w, p.l
    q, rem = divmod(l, w - 1)
    wheel = _wheel(n, k, not q)
    result = [(i * n + x, i * n + y) for i in range(w) for x, y in wheel]
    ports = None if q else _ports(n, w, l)
    slope = _unit(isqrt(n // 2) if k == 3 else isqrt(2 * n) + 1, n)
    jump = _unit(max(1, n // (q + 1)), n)

    # Каждая пара слоёв имеет одну ориентацию. Смещение 1 представлено
    # всегда (NL≥3), что вместе с циклами внутри слоёв даёт связность.
    for d in range(1, w // 2 + 1):
        opposite = 2 * d == w
        layers = range(w // 2 if opposite else w)
        if ports is not None:
            t = len(ports[d])
            if not t:
                continue
            h = _unit(isqrt(2 * t) + 1, t)
            for i in layers:
                j = (i + d) % w
                for v, x in enumerate(ports[d]):
                    y = ports[w - d][(h * v + d * d) % t]
                    result.append((i * n + x, j * n + y))
            continue

        # Сверх q полных паросочетаний добавляем по два контакта для
        # каждого малого d и, если нужно, по одному для противоположных
        # слоёв. При нечётных W и rem число N чётно. Тогда на следующем
        # смещении отправляем только чётные x, получая ровно нечётные y.
        extra = d <= rem // 2 or (opposite and rem % 2 == 1)
        half = w % 2 == rem % 2 == 1 and d == rem // 2 + 1
        shift = (1 - q) % 2 if half else d * d
        for v in range(q + int(extra or half)):
            # Разные v дают разные образы x. Для одинакового знака это
            # следует из обратимости jump. При смене знака N чётно,
            # jump нечётно и образы имеют разную чётность.
            h = -slope if n % 2 == 0 and v % 2 else slope
            xs = range(0, n, 2 if half and v == q else 1)
            for i in layers:
                j = (i + d) % w
                for x in xs:
                    y = (h * x + jump * v + shift) % n
                    result.append((i * n + x, j * n + y))

    return [(x, y) if x < y else (y, x) for x, y in result]
