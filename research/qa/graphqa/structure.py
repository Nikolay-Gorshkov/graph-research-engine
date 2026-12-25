"""Проверка структуры графа и вычисление расстояний поиском в ширину."""

from collections import Counter, deque

from .common import CFG, calc


def python_bfs(v, edges):
    """Вычисляет диаметр, число наиболее удалённых пар и сумму расстояний.

    @param v Общее число вершин графа.
    @param edges Неориентированные рёбра в нумерации с нуля.
    """
    adj = [[] for _ in range(v)]
    for a, b in edges:
        adj[a].append(b)
        adj[b].append(a)
    counts = Counter()
    for i in range(v):
        q = deque([i])
        dist = [-1] * v
        dist[i] = 0
        while q:
            a = q.popleft()
            for b in adj[a]:
                if dist[b] < 0:
                    dist[b] = dist[a] + 1
                    q.append(b)
        counts.update(dist[i + 1 :])
    if -1 in counts:
        raise ValueError("Граф несвязен")
    return [max(counts), counts[max(counts)], sum(x * y for x, y in counts.items())]


def moore(v, d):
    """Вычисляет наименьшую глубину, совместимую с границей Мура.

    @param v Общее число вершин графа.
    @param d Степень вершины построенного графа.
    """
    capacity, h, layer = 1, 0, d
    while capacity < v:
        capacity += layer
        h += 1
        layer *= d - 1
    return h


def validate_score(v, d, score):
    """Сверяет диапазоны метрик и тождества суммы расстояний при диаметрах от одного до трёх.

    @param v Общее число вершин графа.
    @param d Степень вершины построенного графа.
    @param score Диаметр, число пар на диаметре и сумма расстояний.
    """
    if len(score) != 3 or any(type(x) is not int for x in score):
        raise ValueError("Неверный формат Φ")
    D, q, T = score
    pairs = v * (v - 1) // 2
    E = v * d // 2
    if not moore(v, d) <= D < v or not 1 <= q <= pairs or not pairs <= T <= pairs * D:
        raise ValueError(f"Связность или границы Φ · {score}")
    if D == 1 and (E != pairs or q != pairs or T != pairs):
        raise ValueError("D=1 требует полного графа")
    if D == 2 and (q != pairs - E or T != calc("sum_D2", pairs=pairs, edges=E)):
        raise ValueError("Нарушено тождество D=2")
    if D == 3 and T != calc("sum_D3", pairs=pairs, edges=E, q=q):
        raise ValueError("Нарушено тождество D=3")


def edge_set(edges, v):
    """Нормализует рёбра, отвергая петли, повторы и недопустимые номера.

    @param edges Неориентированные рёбра в нумерации с нуля.
    @param v Общее число вершин графа.
    """
    out = set()
    for i, pair in enumerate(edges):
        if not isinstance(pair, (list, tuple)) or len(pair) != 2:
            raise ValueError(f"edges[{i}] · ожидается пара")
        a, b = pair
        if type(a) is not int or type(b) is not int or not (0 <= a < v and 0 <= b < v and a != b):
            raise ValueError(f"edges[{i}] · петля или выход за диапазон · {pair}")
        uv = (a, b) if a < b else (b, a)
        if uv in out:
            raise ValueError(f"edges[{i}] · повтор {uv}")
        out.add(uv)
    return out


def check_graph(params, edges, *, parent=None, expected=None, score=python_bfs):
    """Проверяет степени каждого типа и совпадение размеченных копий с указанным основанием.

    @param params Параметры этапов I, II или III.
    @param edges Неориентированные рёбра в нумерации с нуля.
    @param parent Полный список рёбер размеченного основания для сравнения.
    @param expected Заявленная тройка показателей расстояний для сверки.
    @param score Функция вычисления диаметра и распределения расстояний.
    @return Порядок, степень, число рёбер, показатели расстояний и граница Мура.
    """
    n, k, w, l, c, m = (params.get(a, default) for a, default in zip("NKWLCM", (None, None, 1, 0, 1, 0)))
    if any(type(x) is not int for x in (n, k, w, l, c, m)):
        raise ValueError("Параметры должны быть целыми")
    v = n * w * c
    d = k + l + m
    if not (n >= 4 and 3 <= k < n and n * k % 2 == 0 and w >= 1 and c >= 1 and v <= CFG["order_limit"]):
        raise ValueError("Нужны N ≥ 4, 3 ≤ K < N, чётное NK и допустимый размер графа")
    if (w == 1 and (l or c != 1)) or (w > 1 and not 1 <= l <= n * (w - 1)) or n * w * l % 2:
        raise ValueError("Недопустимые W,L или нечётное NWL")
    if (c == 1 and m) or (c > 1 and not 1 <= m <= n * w * (c - 1)) or v * m % 2:
        raise ValueError("Недопустимые C,M или нечётное NWCM")
    if (
        calc("order", N=n, W=w, C=c) != v
        or calc("degree", K=k, L=l, M=m) != d
        or calc("edges", v=v, d=d) != v * d // 2
        or calc("pairs", v=v) != v * (v - 1) // 2
    ):
        raise ValueError("Формулы числа вершин, степени, рёбер или пар расходятся с моделью")
    graph = edge_set(edges, v)
    if len(graph) != v * d // 2:
        raise ValueError(f"|E|={len(graph)} вместо {v * d // 2}")
    size = n * w if c > 1 else n
    frozen = {e for e in graph if e[1] < size}
    if parent is not None and frozen != edge_set(parent, size):
        raise ValueError("Изменён размеченный родитель")
    if c > 1:
        check_graph(dict(N=n, K=k, W=w, L=l), list(frozen), score=score)
    else:
        if any((i, i + 1) not in frozen for i in range(n - 1)) or (0, n - 1) not in frozen:
            raise ValueError("Утрачено ребро выделенного кольца")
    outer = m if c > 1 else l
    inner_degree = [0] * v
    outer_degree = [0] * v
    for a, b in graph:
        if a // size == b // size:
            if (a % size, b % size) not in frozen:
                raise ValueError(f"Не совпадает копия родителя · {(a, b)}")
            inner_degree[a] += 1
            inner_degree[b] += 1
        else:
            outer_degree[a] += 1
            outer_degree[b] += 1
    if inner_degree != [d - outer] * v or outer_degree != [outer] * v:
        u = next(i for i in range(v) if (inner_degree[i], outer_degree[i]) != (d - outer, outer))
        raise ValueError(
            f"Степени вершины {u} · {(inner_degree[u], outer_degree[u])} вместо {(d - outer, outer)}"
        )
    result = score(v, edges)
    validate_score(v, d, result)
    if expected is not None and (
        not isinstance(expected, (tuple, list))
        or any(type(x) is not int for x in expected)
        or list(expected) != result
    ):
        raise ValueError(f"Φ записано {expected}, BFS даёт {result}")
    return dict(order=v, degree=d, edges=len(graph), score=result, moore=moore(v, d))
