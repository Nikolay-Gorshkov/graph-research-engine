# /// script
# requires-python = ">=3.11,<3.13"
# dependencies = ["ortools==9.12.4544"]
# ///
"""Необходимые условия для J из §§4.11–4.12 docs/bounds.md.

Запуск из корня репозитория с помощью uv run research/check_six_nine.py.
В основном движке эта зависимость и этот перебор не используются.
"""

from functools import lru_cache
from itertools import combinations, combinations_with_replacement, product

from ortools.sat.python import cp_model

LAYERS = range(6)
COLORS = range(12)
BITS = range(2)
# Все графы на шести вершинах с циклом и не более чем четырьмя рёбрами.
CASES = {
    "Треугольник": ((1, 2), (1, 3), (2, 3)),
    "Треугольник с листом": ((0, 3), (0, 4), (0, 5), (4, 5)),
    "Четырёхугольник": ((0, 3), (0, 4), (3, 5), (4, 5)),
    "Треугольник и ребро": ((0, 5), (1, 2), (1, 3), (2, 3)),
}


def _splits(outgoing, degree):
    """Фиксируем долю 0 для первой исходящей стрелки перестановкой долей."""
    for size in range(max(1, len(outgoing))):
        if abs(len(outgoing) - 2 * size) <= degree:
            for ones in combinations(outgoing[1:], size):
                yield {k: int(k in ones) for k in outgoing}


def _leaves_allowed(adj, arrows, quota):
    for i, targets in enumerate(adj):
        if len(targets) != 1:
            continue
        j = next(iter(targets))
        if quota[2 * i] == 1:
            if not arrows[i].keys() <= adj[j]:
                return False
        elif not any(max(quota[2 * k : 2 * k + 2]) >= 3 for k in adj[j] - {i}):
            return False
    return True


def _via_two_arrows(i, j, adj, arrows):
    """Сколько путей через две чистые стрелки ведёт из доли x в долю y."""
    counts = [0] * 4
    for k in LAYERS:
        if k in (i, j) or k in adj[i] or k in adj[j]:
            continue
        for a, b, t in product(BITS, repeat=3):
            left = arrows[i].get(k) == a or arrows[k].get(i) == t
            right = arrows[j].get(k) == b or arrows[k].get(j) == t
            counts[2 * a + b] += int(left and right)
    return counts


def _tables(edges):
    """Чистые стрелки вне J и максимальные по координатам числа путей."""
    adj = [set() for _ in LAYERS]
    for i, j in edges:
        adj[i].add(j)
        adj[j].add(i)
    clean = [pair for pair in combinations(LAYERS, 2) if pair not in edges]
    tables = {}
    for directions in product(BITS, repeat=len(clean)):
        outgoing = [[] for _ in LAYERS]
        for pair, bit in zip(clean, directions):
            outgoing[pair[bit]].append(pair[1 - bit])
        choices = [_splits(outgoing[i], len(adj[i])) for i in LAYERS]
        for split in product(*choices):
            arrows = list(split)
            quota = []
            for i, row in enumerate(arrows):
                difference = abs(len(row) - 2 * sum(row.values()))
                quota.extend((len(adj[i]) - difference, len(adj[i]) + difference))
                if len(row) < 2 * sum(row.values()):
                    arrows[i] = {k: 1 - a for k, a in row.items()}
            if not _leaves_allowed(adj, arrows, quota):
                continue
            # Изолированные слои участвуют только в путях по двум стрелкам.
            matching = set()
            for i, row in enumerate(arrows):
                for j, a in row.items():
                    if adj[i] and adj[j]:
                        for b in BITS:
                            x, y = 2 * i + a, 2 * j + b
                            matching.update(((x, y), (y, x)))
            key = tuple(quota), frozenset(matching)
            counts = tuple(t for i, j in edges for t in _via_two_arrows(i, j, adj, arrows))
            tables.setdefault(key, set()).add(counts)
    for (quota, matching), candidates in tables.items():
        maximal = []
        for counts in sorted(candidates, key=sum, reverse=True):
            if any(all(a <= b for a, b in zip(counts, old)) for old in maximal):
                continue
            maximal.append(counts)
            yield quota, matching, counts


@lru_cache(maxsize=None)
def _profiles(labels, degree):
    """Числа соседей в долях остальных слоёв, смежных в J."""
    profiles = []
    for contacts in combinations_with_replacement(labels, degree):
        if degree - len(set(contacts)) <= 2:
            profiles.append({y: contacts.count(y) for y in labels})
    return profiles


def _capacity(x, y, profile, adj, quota, matching):
    """Верхняя граница путей кроме двух чистых стрелок.

    Возвращаются две оценки — для целей в Y и для целей в обеих долях её слоя.
    Вторая используется только при отсутствии прямых контактов в этом слое.
    """
    single = profile[y]
    both = 0
    for k, number in profile.items():
        if k // 2 == y // 2 or not number:
            continue
        if k in adj[y]:
            single += number * min(quota[k] - 1, 3)
            both += number * (quota[k] - 1)
        else:
            single += number * int((k, y) in matching)
            both += number * (int((k, y) in matching) + int((k, y ^ 1) in matching))
    for k in adj[y]:
        if k // 2 != x // 2 and (x, k) in matching:
            single += min(quota[k], 3)
            both += quota[k]
    return single, both


def _infeasible(edges, quota, matching, counts):
    adj = [[] for _ in COLORS]
    pure = {}
    for idx, (i, j) in enumerate(edges):
        for a, b in product(BITS, repeat=2):
            x, y = 2 * i + a, 2 * j + b
            pure[x, y] = pure[y, x] = counts[4 * idx + 2 * a + b]
            adj[x].append(y)
            adj[y].append(x)
    model = cp_model.CpModel()
    h = {}
    for x, y in pure:
        if x < y:
            h[x, y] = h[y, x] = model.new_int_var(0, 27, "")
    p = {pair: model.new_int_var(0, 9, "") for pair in pure}
    for x, labels in enumerate(adj):
        if not labels:
            continue
        rows = []
        groups = {}
        for profile in _profiles(tuple(labels), quota[x]):
            if any(profile[y] and quota[y] == 0 for y in labels):
                continue
            multiplicity = model.new_int_var(0, 9, "")
            rows.append((profile, multiplicity))
            for y in labels:
                if profile[y ^ 1]:
                    continue
                single, both = _capacity(x, y, profile, adj, quota, matching)
                need = 9 - single - pure[x, y]
                if need > 0:
                    groups.setdefault((y, False, need), []).append(multiplicity)
                need = 18 - both - pure[x, y] - pure[x, y ^ 1]
                if not profile[y] and y % 2 == 0 and need > 0:
                    groups.setdefault((y, True, need), []).append(multiplicity)
        model.add(sum(n for _, n in rows) == 9)
        for y in labels:
            model.add(sum(n * r[y] for r, n in rows) == h[x, y])
            model.add(sum(n for r, n in rows if r[y]) == p[x, y])
        for (y, both, need), group in groups.items():
            present = model.new_bool_var("")
            model.add(sum(group) == 0).only_enforce_if(present.Not())
            available = p[y, x ^ 1] + (p[y ^ 1, x ^ 1] if both else 0)
            model.add(available >= need).only_enforce_if(present)
    for i, j in edges:
        for a, b in ((2 * i, 2 * j), (2 * j, 2 * i)):
            for x in (a, a + 1):
                # Четыре полные поддержки дают чистую стрелку лишь при 18 рёбрах.
                # При наличии дополнительных рёбер эту пару оставляем в J.
                full = model.new_bool_var("")
                total = p[x, b] + p[x, b + 1] + p[b, x] + p[b + 1, x]
                model.add(total <= 35).only_enforce_if(full.Not())
                model.add(sum(h[t, u] for t in (a, a + 1) for u in (b, b + 1)) >= 19).only_enforce_if(full)
    solver = cp_model.CpSolver()
    solver.parameters.num_search_workers = 1
    return solver.solve(model) == cp_model.INFEASIBLE


def check(edges):
    """Количество таблиц и число тех, для которых запрет не доказан."""
    total = unresolved = 0
    for table in _tables(edges):
        total += 1
        if not _infeasible(edges, *table):
            unresolved += 1
    return total, unresolved


if __name__ == "__main__":
    for name, edges in CASES.items():
        total, unresolved = check(edges)
        print(f"{name}. Проверено {total}, осталось {unresolved}", flush=True)
        if not total or unresolved:
            raise SystemExit("Проверка не завершена.")
