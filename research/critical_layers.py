"""Независимая проверка граничного семейства при 4 ≤ W ≤ 7, L = 1.

Запуск: python3 critical_layers.py. Нужна только стандартная библиотека.
Код перечисляет системы троек по критерию из docs/critical_layers.md,
строит графы по найденным системам и измеряет диаметр обходом в ширину.
Для W=4 отдельно перебирает все 64 биекции между шестью парами групп.
Число классов проверяется на размеченных графах с перестановками слоёв.
Общие оценки проверяются на целочисленных векторах без вызова движка.
"""

from collections import Counter, deque
from itertools import combinations, combinations_with_replacement, permutations, product
from math import factorial, prod


def partitions(size, minimum=2):
    """Разбиения размера на длины циклов в неубывающем порядке."""
    if not size:
        yield ()
    for first in range(minimum, size + 1):
        for rest in partitions(size - first, first):
            yield (first, *rest)


def cycles(labels, sizes):
    """Рёбра последовательных циклов, с двумя рёбрами при длине 2."""
    it = iter(labels)
    for size in sizes:
        cycle = [next(it) for _ in range(size)]
        yield from zip(cycle, cycle[1:] + cycle[:1])


def systems(w, sizes):
    """Все размеченные системы троек с фиксированными циклами у слоя 0."""
    links = [(0, a, b) for a, b in cycles(range(1, w), sizes)]
    chosen = [tuple(sorted(t)) for t in links]
    need = Counter({p: 2 for p in combinations(range(w), 2)})
    for t in chosen:
        need.subtract(combinations(t, 2))

    def visit():
        # Выбираем минимальную незакрытую пару и все её оставшиеся тройки.
        pair = next((p for p in need if need[p]), None)
        if pair is None:
            if all(link_sizes(w, chosen, a) == sizes for a in range(w)):
                yield tuple(chosen)
            return
        a, b = pair
        possible = [c for c in range(b + 1, w) if need[a, c] and need[b, c]]
        for others in combinations_with_replacement(possible, need[pair]):
            extra = [(a, b, c) for c in others]
            counts = Counter(p for t in extra for p in combinations(t, 2))
            if any(need[p] < value for p, value in counts.items()):
                continue
            chosen.extend(extra)
            need.subtract(counts)
            yield from visit()
            need.update(counts)
            del chosen[-len(extra) :]

    yield from visit()


def link_sizes(w, triples, a):
    """Размеры компонент 2-регулярного мультиграфа связи слоя a."""
    adj = {b: [] for b in range(w) if b != a}
    for t in triples:
        if a in t:
            b, c = sorted(set(t) - {a})
            adj[b].append(c)
            adj[c].append(b)
    if not all(len(v) == 2 for v in adj.values()):
        raise ValueError("Нарушена кратность пары")
    sizes = []
    while adj:
        todo, size = [next(iter(adj))], 0
        while todo:
            b = todo.pop()
            if b in adj:
                size += 1
                todo.extend(adj.pop(b))
        sizes.append(size)
    return tuple(sorted(sizes))


def diameter(graph):
    """Максимальное расстояние по результатам обходов из всех вершин."""
    answer = 0
    for start in graph:
        queue, dist = deque([start]), {start: 0}
        while queue:
            u = queue.popleft()
            for v in graph[u]:
                if v not in dist:
                    dist[v] = dist[u] + 1
                    queue.append(v)
        if len(dist) != len(graph):
            raise ValueError("Граф несвязен")
        answer = max(answer, max(dist.values()))
    return answer


def measure(w, triples, flips=None):
    """Строит цилиндр по инцидентностям троек, проверяет степени и диаметр."""
    n = 2 * (w - 1)
    groups = {pair: [] for pair in combinations(range(w), 2)}
    for index, t in enumerate(triples):
        for pair in combinations(t, 2):
            groups[pair].append(index)
    graph = {}
    for a in range(w):
        layer = {
            (a, b, i) for pair, ids in groups.items() if a in pair for b in pair if b != a for i in ids
        }
        if len(layer) != n:
            raise ValueError("Неверное число вершин слоя")
        for u in layer:
            graph[u] = {v for v in layer if u[1] != v[1] and u[2] != v[2]}
            if len(graph[u]) != n - 3:
                raise ValueError("Неверная степень основания")
    for step, ((a, b), (i, j)) in enumerate(groups.items()):
        cross = triples[i] != triples[j] if flips is None else flips[step]
        for x, y in zip([i, j], [j, i] if cross else [i, j]):
            u, v = (a, b, x), (b, a, y)
            graph[u].add(v)
            graph[v].add(u)
    if not all(len(neighbors) == n - 2 for neighbors in graph.values()):
        raise ValueError("Неверная степень цилиндра")
    return diameter(graph)


def upper_bound(w, sizes):
    """Строит доминирующие пары полным поиском для всех типов дополнения."""
    n = 2 * (w - 1)
    vertices = set(range(n))
    graph = {u: vertices - {u} for u in vertices}
    for u, v in cycles(range(n), sizes):
        graph[u].remove(v)
        graph[v].remove(u)

    def partition(free):
        if not free:
            yield []
            return
        a = min(free)
        for b in sorted(free - {a}):
            if graph[a] | graph[b] | {a, b} == vertices:
                for rest in partition(free - {a, b}):
                    yield [(a, b), *rest]

    pairs = next(partition(vertices))
    groups = {(a, b): pair for a in range(w) for b, pair in zip(sorted(set(range(w)) - {a}), pairs)}
    cylinder = {(a, u): {(a, v) for v in graph[u]} for a in range(w) for u in vertices}
    for a, b in combinations(range(w), 2):
        for u, v in zip(groups[a, b], groups[b, a]):
            cylinder[a, u].add((b, v))
            cylinder[b, v].add((a, u))
    return diameter(cylinder)


def orbit(item, permute):
    """Орбита одного элемента под действием циклической группы."""
    points = {item}
    new = permute(item)
    while new != item:
        points.add(new)
        new = permute(new)
    return points


def fixed(triples, assignment_count, perm):
    """Число соединений для данной системы, сохраняемых перестановкой слоёв."""
    w = len(perm)
    length = len(orbit(0, perm.__getitem__))
    if any(len(orbit(a, perm.__getitem__)) != length for a in range(1, w)):
        return 0

    def action(t):
        return tuple(sorted(perm[a] for a in t))

    if Counter(map(action, triples)) != Counter(triples):
        return 0
    answer = assignment_count ** (w // length)
    doubled = {t for t, count in Counter(triples).items() if count == 2}
    while doubled:
        group = orbit(min(doubled), action)
        doubled.difference_update(group)
        if len(group) == length:
            answer *= 4
        # В короткой орбите три слоя циклически сдвигаются. Допустима одна склейка.
        elif len(group) * 3 != length:
            raise ValueError("Недопустимый стабилизатор тройки")
    return answer


def count_orbits(w, sizes):
    """Размеченные конфигурации и число орбит для длин циклов окрестности."""
    sym = prod(factorial(k) * (2 if r == 2 else 2 * r) ** k for r, k in Counter(sizes).items())
    # По два чередования рёбер на цикл дополнения и все разметки стянутых циклов.
    assign = 2 ** len(sizes) * sym
    labelled, total = 0, 0
    for triples in systems(w, sizes):
        labelled += fixed(triples, assign, tuple(range(w)))
        total += sum(fixed(triples, assign, p) for p in permutations(range(w)))
    normal = factorial(w - 1) // sym
    # Все перенумерации T_0 равноправны, потому делим сумму на W! / normal.
    classes, rem = divmod(total, w * sym)
    if rem:
        raise ValueError("Нецелое число классов")
    return labelled * normal, classes


def direct_four():
    """Проверка без формулы Бёрнсайда для дополнения C6 и четырёх слоёв."""
    layers, vertices = range(4), range(6)

    def options(a):
        # Присваиваем номера соседних слоёв смежным парам в дополнении C6.
        for start in range(2):
            for groups in permutations(sorted(set(layers) - {a})):
                row = [groups[((u + start) % 6) // 2] for u in vertices]
                # Ключ из номера слоя и метки другой группы несоседа.
                yield {
                    (b, row[(u + 1) % 6] if row[u - 1] == b else row[u - 1]): u for u, b in enumerate(row)
                }

    def renamed(rows, order):
        ids = {a: i for i, a in enumerate(order)}
        return tuple(tuple(sorted((ids[b], ids[c], rows[a][b, c]) for b, c in rows[a])) for a in order)

    seen, labelled, classes = set(), 0, 0
    for rows in product(*(options(a) for a in layers)):
        labelled += 1
        key = renamed(rows, layers)
        if key in seen:
            continue
        graph = {}
        for a in layers:
            for (b, c), u in rows[a].items():
                d = 6 - a - b - c
                graph[a, u] = {(a, (u + offset) % 6) for offset in (2, 3, 4)}
                graph[a, u].add((b, rows[b][a, d]))
        if diameter(graph) != 3:
            raise ValueError("Нарушена достижимость за три шага")
        for order in permutations(layers):
            seen.add(renamed(rows, order))
        if key not in seen:
            raise ValueError("Орбита не содержит представителя")
        classes += 1
    if len(seen) != labelled:
        raise ValueError("В орбитах есть лишние конфигурации")
    return labelled, classes


def compositions(total, parts):
    """Все упорядоченные распределения total добавочных вершин по parts группам."""
    if parts == 1:
        yield (total,)
        return
    for first in range(total + 1):
        for rest in compositions(total - first, parts - 1):
            yield (first, *rest)


def cross(left, right):
    """Число упорядоченных пар с различными индексами групп."""
    return sum(a * b for i, a in enumerate(left) for j, b in enumerate(right) if i != j)


def capacity_audit(check=None):
    """Проверяет оценки числа пар и минимальных квот полным перебором малых векторов."""
    cases = 0
    for t in range(2, 6):
        for k in range(t, t + 5):
            # Можно довести суммы до k, добавление соседей не уменьшает покрытие.
            rows = [tuple(1 + x for x in v) for v in compositions(k - t, t)]
            maximum = max(cross(a, b) for a in rows for b in rows)
            if maximum != (k - 1) ** 2 + t - 1:
                raise ValueError((k, t, maximum))
            for s in range(2, 5):
                for e in range(6):
                    n = (t + 1) * s + e
                    h = k - 1
                    c, rem = divmod(n - 2 * s - 1, h)
                    c, d = c + 1, rem + 1
                    g = t * c - min(t, e // d) - max(0, e - t * d) // h
                    quota = (s * (t - 1) + h - 1) // h
                    vectors = [tuple(s + x for x in v) for v in compositions(e, t)]
                    min_pairs = min(cross(a, b) for a in vectors for b in vectors)
                    if min_pairs != (t - 1) * s * (2 * n - (t + 2) * s):
                        raise ValueError((n, k, t, s, min_pairs))
                    smallest = None
                    for b in vectors:
                        needs = tuple((sum(b) - size + h - 1) // h for size in b)
                        if min(needs) < quota:
                            raise ValueError((n, k, t, s, b))
                        smallest = sum(needs) if smallest is None else min(smallest, sum(needs))
                        for a in vectors:
                            if sum(x * y for x, y in zip(needs, a)) < s * g + e * quota:
                                raise ValueError((n, k, t, s, a, b))
                            cases += 1
                    if check is not None:
                        # Восстанавливаем порог из перебора, не используя формулы c,d.
                        expected = min_pairs <= s * maximum and s * smallest + e * quota <= k * s
                        if check(n, k, t + 2, s) != expected:
                            raise ValueError((n, k, t + 2, s, expected))
                    if smallest != g:
                        raise ValueError((n, k, t, s, smallest, g))
    return cases


def cubic_graphs():
    """Все простые кубические графы на восьми вершинах с фиксированными соседями нуля."""

    def visit(a, edges, degree):
        if a == 8:
            yield edges
            return
        free = [b for b in range(a + 1, 8) if degree[b] < 3]
        for others in combinations(free, 3 - degree[a]):
            for b in others:
                degree[b] += 1
            yield from visit(a + 1, edges + [(a, b) for b in others], degree)
            for b in others:
                degree[b] -= 1

    yield from visit(1, [(0, 1), (0, 2), (0, 3)], [3, 1, 1, 1, 0, 0, 0, 0])


def cubic_contradiction(edges):
    """Исключает две удвоенные тройки в каждом из 12 слоёв по вынужденным тройкам."""
    # Оставшиеся тройки — трёхрёберные паросочетания этого кубического графа.
    need = {p: 2 for p in combinations(range(12), 2) if set(edges[p[0]]).isdisjoint(edges[p[1]])}
    possible = [tuple(combinations(t, 2)) for t in combinations(range(12), 3)]
    depth = 0
    while need:
        possible = [t for t in possible if all(p in need for p in t)]
        count = Counter(p for t in possible for p in t)
        if any(count[p] < n for p, n in need.items()):
            return depth, "under"
        forced = [t for t in possible if any(count[p] == need[p] for p in t)]
        if not forced:
            break
        for t in forced:
            possible.remove(t)
            for p in t:
                need[p] -= 1
        depth += 1
        if min(need.values()) < 0:
            return depth, "over"
        need = {p: n for p, n in need.items() if n}
    raise ValueError("Противоречие не установлено", edges)


def main():
    """Проверка всех возможных форм связей и контроль ошибочной склейки."""
    print("W,link,systems,D3")
    for w in range(4, 8):
        feasible = set()
        for sizes in partitions(w - 1):
            counts = Counter(measure(w, t) for t in systems(w, sizes))
            if set(counts) - {3}:
                raise ValueError((w, sizes, counts))
            if counts:
                feasible.add(tuple(2 * s for s in sizes))
            print(w, "+".join(map(str, sizes)), sum(counts.values()), counts[3], sep=",")
        if bool(feasible) != (w % 3 != 2):
            raise ValueError("Нарушена формула общего минимума")
        for shape in partitions(2 * (w - 1), minimum=3):
            d = upper_bound(w, shape)
            if d not in (3, 4) or (d == 3 and shape not in feasible):
                raise ValueError((w, shape, d))
    t = tuple(combinations(range(4), 3))
    outcomes = Counter(measure(4, t, f) for f in product([False, True], repeat=6))
    if outcomes != {3: 1, 4: 63}:
        raise ValueError(outcomes)
    print("Все биекции при W=4", dict(sorted(outcomes.items())))
    print("W,complement,labelled,classes")
    for w in range(4, 8):
        for sizes in partitions(w - 1):
            values = count_orbits(w, sizes)
            if w == 4 and values != direct_four():
                raise ValueError("Результаты двух подсчётов разошлись")
            print(w, "+".join(str(2 * s) for s in sizes), *values, sep=",")
    print("Проверено пар векторов размеров групп", capacity_audit())
    rejected = Counter(cubic_contradiction(edges) for edges in cubic_graphs())
    print("Причины исключения кубических графов", dict(sorted(rejected.items())))


if __name__ == "__main__":
    main()
