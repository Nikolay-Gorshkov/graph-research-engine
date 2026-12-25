"""Число треугольников и диаметр цилиндра при (N,K,W,L) = (9,4,2,1).

Запуск из корня проекта
    python3 -B research/triangles9.py

Сначала строим все основания и решаем задачу о паросочетании независимо
от таблиц. Затем сверяем классы, рёбра и расстояния с сохранёнными графами.
"""

import gzip
import json
from collections import Counter, deque
from itertools import combinations
from pathlib import Path

if not __debug__:
    raise SystemExit("Для проверки нужен Python без параметра -O")

## Множество номеров вершин.
V = range(9)
## Все неупорядоченные пары различных вершин.
PAIRS = set(combinations(V, 2))
## Рёбра выделенного девятиугольника.
CYCLE = {(i, i + 1) for i in range(8)} | {(0, 8)}
## Сжатый файл примеров по фиксированным основаниям.
DATA = Path(__file__).resolve().parent / "inputs" / "R_edges.jsonl.gz"


def chord_sets():
    """Перебирает наборы хорд, повышающие степень каждой из девяти вершин до четырёх."""
    need = [2] * 9

    def fill(i, edges):
        """Выбирает недостающие хорды в первой ещё не заполненной позиции."""
        if i == 9:
            yield edges
            return
        choices = [j for j in range(i + 1, 9) if need[j] and (i, j) not in CYCLE]
        for ends in combinations(choices, need[i]):
            for j in ends:
                need[j] -= 1
            yield from fill(i + 1, edges | {(i, j) for j in ends})
            for j in ends:
                need[j] += 1

    yield from fill(0, set())


def canonical(chords):
    """Находит наименьший образ хорд среди девяти поворотов и девяти отражений.

    @param chords Хорды одной копии колеса.
    """

    def image(a, sign):
        """Применяет одно преобразование выделенного цикла к концам всех хорд."""
        p = [(a + sign * i) % 9 for i in V]
        return tuple(sorted((min(p[i], p[j]), max(p[i], p[j])) for i, j in chords))

    return min(image(a, sign) for a in V for sign in (-1, 1))


def triangles(edges):
    """Считает треугольники по неупорядоченным тройкам вершин.

    @param edges Неориентированные рёбра в нумерации с нуля.
    """
    return sum((a, b) in edges and (a, c) in edges and (b, c) in edges for a, b, c in combinations(V, 3))


def distances(n, edges):
    """Вычисляет число неупорядоченных пар на каждом положительном расстоянии.

    @param n Число вершин в колесе.
    @param edges Неориентированные рёбра в нумерации с нуля.
    """
    neighbors = [set() for _ in range(n)]
    for a, b in edges:
        assert 0 <= a < b < n
        neighbors[a].add(b)
        neighbors[b].add(a)
    counts = Counter()
    for start in range(n):
        queue = deque([start])
        dist = {start: 0}
        while queue:
            x = queue.popleft()
            for y in neighbors[x] - dist.keys():
                dist[y] = dist[x] + 1
                queue.append(y)
        assert len(dist) == n
        counts.update(dist[y] for y in range(start + 1, n))
    return [counts[d] for d in range(1, max(counts) + 1)]


def matchings(h, p=()):
    """Перечисляет подходящие перестановки по несмежным парам, не используя число треугольников.

    Несмежная пара должна перейти в ребро. После назначения образов
    обоих концов нарушение уже нельзя исправить продолжением перестановки.

    @param h Полное множество рёбер колеса.
    @param p Уже назначенные образы первых вершин.
    """
    j = len(p)
    if j == 9:
        yield p
        return
    for y in V:
        if y not in p and all((i, j) in h or (min(x, y), max(x, y)) in h for i, x in enumerate(p)):
            yield from matchings(h, p + (y,))


def census():
    """Сопоставляет классы оснований, треугольники и достижимость диаметра два."""
    multiplicity = Counter(canonical(f) for f in chord_sets())
    spectrum = Counter()
    local = {}
    labelled = total = classes = 0
    for key, size in multiplicity.items():
        h = CYCLE | set(key)
        assert len(h) == 18 and all(sum(i in e for e in h) == 4 for i in V)
        assert distances(9, h) == [18, 18]
        t, other = triangles(h), triangles(PAIRS - h)
        good = set(matchings(h))
        # Обмен слоёв меняет перестановку на обратную.
        total += len(good)
        orbits = set()
        for p in good:
            inverse = tuple(p.index(i) for i in V)
            assert inverse in good
            orbits.add(min(p, inverse))
        classes += len(orbits)
        assert t + other == 12
        assert bool(good) == (t == other), (key, t, other, good)
        # Если диаметр два невозможен, тождественная склейка даёт три.
        local[key] = 2 if good else 3
        spectrum[t, other, local[key]] += 1
        labelled += size * bool(good)
    print(
        "Наборов хорд",
        multiplicity.total(),
        "из них с диаметром цилиндра два",
        labelled,
    )
    print("Треугольники H | В дополнении | D₂(H) | Классов оснований")
    for (t, other, d), count in sorted(spectrum.items()):
        print(f"{t:14} | {other:12} | {d:5} | {count:17}")
    print("Паросочетаний на представителях", total, "классов цилиндров", classes)
    assert (multiplicity.total(), labelled) == (2316, 552)
    assert (len(local), Counter(local.values())[2]) == (169, 41)
    assert classes == 183
    return local


def compare(local):
    """Сравнивает результат независимого перебора с примерами локальных задач.

    @param local Итоги независимого перебора для каждого основания.
    """
    seen, ids = set(), set()
    with gzip.open(DATA, "rt", encoding="utf-8") as source:
        for row in map(json.loads, source):
            if tuple(row[k] for k in "nkwl") != (9, 4, 2, 1):
                continue
            f = {tuple(sorted(e)) for e in row["F1"]}
            links = {tuple(sorted(e)) for e in row["F2"]}
            assert f <= PAIRS - CYCLE
            assert len(f) == len(row["F1"]) == len(row["F2"]) == 9
            assert all(0 <= a < 9 <= b < 18 for a, b in links)
            assert sorted(v for e in links for v in e) == list(range(18))
            key = canonical(f)
            assert key not in seen and key in local, row["wheel_id"]
            seen.add(key)
            ids.add(row["wheel_id"])
            h = CYCLE | f
            graph = h | {(9 + a, 9 + b) for a, b in h} | links
            hist = distances(18, graph)
            assert hist == row["distances"] and len(hist) == row["D"] == local[key]
    assert seen == local.keys() and ids == set(range(1, len(local) + 1))
    print(
        "Сверено классов оснований",
        len(seen),
        "из них с диаметром два",
        Counter(local.values())[2],
    )


if __name__ == "__main__":
    compare(census())
