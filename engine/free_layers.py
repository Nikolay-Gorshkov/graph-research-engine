"""Явный стык слоёв по почти квадратным таблицам.

Размеры таблиц и повороты концов выбраны по опытам с малыми цилиндрами.
Это один граф по параметрам. Верхнюю границу даёт только измерение его
диаметра, никаких выводов об отсутствии более коротких путей здесь нет.
"""

from math import gcd, isqrt

from .free_model import Spec


def _steps(n: int, k: int, stride: int) -> list[int]:
    """Пары ходов ±1, ±stride, ±2, ±2stride, ... до нужной степени."""
    limit = k // 2
    steps = {1}
    for i in range(1, limit):
        step = stride * (1 + i // 2) if i % 2 else 1 + i // 2
        step = min(step % n, (-step) % n)
        if 0 < 2 * step < n:
            steps.add(step)
    # Отражения и совпадения удалены. При K<N есть не менее ⌊K/2⌋
    # различных пар, так что малые недостающие шаги всегда существуют.
    for step in range(2, limit + 1):
        if len(steps) == limit:
            break
        steps.add(step)
    return sorted(steps)


def _ports(n: int, w: int, l: int) -> list[list[int]]:
    """NL концов распределяются между W−1 направлениями на круге слоёв.

    На вершину x идут номера xL,...,(x+1)L−1. Назначаем им направления
    периодически. Последний неполный период должен содержать пары d,−d
    целиком. Если его длина нечётна, то W чётно по чётности NWL.
    Ставим W/2 первым в периоде для нечётного остатка и последним иначе.
    Поэтому на каждом стыке с обеих сторон одно и то же число концов.
    """
    offsets = [x for d in range(1, (w + 1) // 2) for x in (d, w - d)]
    if not w % 2:
        if n * l % (w - 1) % 2:
            offsets.insert(0, w // 2)
        else:
            offsets.append(w // 2)
    ports = [[] for _ in range(w)]
    for i in range(n * l):
        ports[offsets[i % (w - 1)]].append(i // l)
    return ports


def layer_edges(p: Spec) -> list[tuple[int, int]] | None:
    """Свидетельство цилиндра в циклической нумерации или None при повторах.

    Для пары слоёв запишем номера концов одной стороны построчно, затем
    прочтём по столбцам. Неполная последняя строка разрешена. Это биекция,
    которая разносит соседние концы. Сдвиг и отражение не меняют биекции.
    При противоположных слоях достаточно одной ориентации пары. Каждый
    конец используется один раз, поэтому внешняя степень ровно L, если
    нет дубликатов. В случае совпадения рёбер отказываемся от шаблона.
    Слой связен по шагу 1. Между слоями есть шаг 1, поскольку NL≥4 и
    направления ±1 идут сразу или после W/2. При W=2 есть одна пара.
    """
    if p.stage != 2:
        return None
    n, k, w, l = p.n, p.k, p.w, p.l
    # При малом числе концов на слой нужны короткие группы соседей.
    # Если двух шагов заведомо не хватит, даём также дальние хорды.
    sparse = l < w - 1
    short = sparse and l * (2 * k + l) >= n * (w - 1)
    # При точной делимости список концов содержит q полных копий
    # каждой метки. Тогда применима аффинная нумерация столбцов.
    # Константы 12, 13 и 5 — параметры конструкции, не оценки диаметра.
    q, remainder = divmod(l, w - 1)
    multiplier = 13 if n % 13 else 3
    # При 12 | N множитель 13 оставляет классы по модулю 12 на месте,
    # а хорда длины 12 не помогает менять класс. Используем таблицу.
    affine = not remainder and n % 12 != 0 and 5 * q <= n and gcd(n, multiplier) == 1
    if affine:
        stride = 12
    elif short:
        stride = 1
    elif sparse:
        stride = max(2, n // k)
    else:
        stride = max(2, n // (k // 2 + 1))
    steps = _steps(n, k, stride)
    base = [(x, (x + step) % n) for step in steps for x in range(n)]
    if k % 2:
        base.extend((x, x + n // 2) for x in range(n // 2))
    edges = [(i * n + min(x, y), i * n + max(x, y)) for i in range(w) for x, y in base]
    ports = _ports(n, w, l)
    for d in range(1, w // 2 + 1):
        m = len(ports[d])
        if not m:
            continue
        width = isqrt(m) if short else (isqrt(4 * m) + 1) // 2
        if sparse:
            offset, sign = (0 if short else m // 3), 1
        else:
            offset, sign = d * (m // 2), (1 if w == 3 else -1)
        if affine:
            # В столбце i метка x идёт в tx+5i+d². При (t,N)=1
            # это перестановка, а 5q≤N гарантирует разные образы
            # для одного x в разных столбцах. Порядок концов в списке
            # равен q*y+i, внешние сдвиг и знак здесь не требуются.
            offset, sign = 0, 1
            columns = (q * ((multiplier * x + 5 * i + d * d) % n) + i for x in range(n) for i in range(q))
        else:
            columns = (j for col in range(width) for j in range(col, m, width))
        pairs = [(x, ports[w - d][(offset + sign * j) % m]) for x, j in zip(ports[d], columns, strict=True)]
        if len(set(pairs)) != m:
            return None
        for i in range(w // 2 if 2 * d == w else w):
            a, b = i * n, (i + d) % w * n
            if a < b:
                edges.extend((a + x, b + y) for x, y in pairs)
            else:
                edges.extend((b + y, a + x) for x, y in pairs)
    return edges
