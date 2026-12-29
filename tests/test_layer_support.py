"""Независимая проверка ограничения 2W ≤ 3N на неполных основаниях."""

from functools import lru_cache
from itertools import combinations

from engine.rules import bound
from research.critical_layers import diameter


@lru_cache(maxsize=None)
def _trees(size):
    """Дерево с заданным числом вершин кодируется кортежем поддеревьев."""
    return tuple(_forests(size - 1))


def _forests(size, lower=1):
    """По одному представителю неупорядоченных корневых лесов с size вершинами."""
    if size == 0:
        yield ()
    for k in range(lower, size + 1):
        for tree in _trees(k):
            for rest in _forests(size - k, k):
                if not rest or _order(rest[0]) > k or tree <= rest[0]:
                    yield (tree, *rest)


@lru_cache(maxsize=None)
def _order(tree):
    return 1 + sum(_order(child) for child in tree)


def _support(forest, w):
    """Два слоя смежны тогда и только тогда, когда не являются предком и потомком."""
    out = []

    def visit(tree, parents):
        i = len(out)
        out.append(set(range(w)) - {i} - parents)
        for a in parents:
            out[a].remove(i)
        for child in tree:
            visit(child, parents | {i})

    for tree in forest:
        visit(tree, set())
    return out


def _viable(g, d):
    """Ищет дополнения степени d, разрешая разные графы в слоях.

    Проверяет необходимые условия на маршруты между несмежными слоями.
    Если условия совместны, измеряет диаметр конкретного построенного свидетеля.
    """
    partners = {}
    groups = {}
    for a, row in enumerate(g):
        for b in sorted(row):
            group = groups[a, b] = [(a, b, i) for i in range(1 + int(not row & g[b]))]
            for u in group:
                partners[u] = (b, a, u[2])
    assert len(partners) == 6 * len(g)
    possible = {x: set() for x in partners}
    constraints = []
    for x, y in combinations(partners, 2):
        a, c, _ = x
        b, e, _ = y
        if a == b:
            possible[x].add(y)
            possible[y].add(x)
        elif b not in g[a] and c != e:
            # Перебираем все пути через партнёра x и все пути через партнёра y.
            ways = []
            for start, end in ((x, y), (y, x)):
                for u in groups.get((start[1], end[0]), ()):
                    ways.append(((partners[start], u), (partners[u], end)))
            constraints.append(ways)

    def solve(allowed):
        while True:
            if any(len(s) < d for s in allowed.values()):
                return False
            changed = False
            for ways in constraints:
                # Остались ровно d несоседей — эти отсутствующие рёбра вынуждены.
                free = [
                    path
                    for path in ways
                    if all(
                        not (v in allowed[u] and (len(allowed[u]) == d or len(allowed[v]) == d))
                        for u, v in path
                    )
                ]
                if not free:
                    return False
                if len(free) == 1:
                    for u, v in free[0]:
                        if v in allowed[u]:
                            allowed[u].remove(v)
                            allowed[v].remove(u)
                            changed = True
            if not changed:
                break
        x = min((u for u in partners if len(allowed[u]) > d), key=lambda u: len(allowed[u]), default=None)
        if x is None:
            graph = {u: (possible[u] - allowed[u]) | {v} for u, v in partners.items()}
            return diameter(graph) <= 4
        for choice in combinations(sorted(allowed[x]), d):
            next_allowed = {k: v.copy() for k, v in allowed.items()}
            for v in allowed[x] - set(choice):
                next_allowed[x].remove(v)
                next_allowed[v].remove(x)
            if solve(next_allowed):
                return True
        return False

    return solve({u: row.copy() for u, row in possible.items()})


def test_support_boundary():
    for w, expected in ((9, (719, 22, 2)), (10, (1842, 8, 0)), (11, (4766, 2, 0)), (12, (12486, 1, 0))):
        trees, degree, candidates = 0, 0, []
        for forest in _forests(w):
            trees += 1
            g = _support(forest, w)
            if any(len(row) > 6 or not row for row in g):
                continue
            degree += 1
            minimal = [sum(1 + int(not row & g[b]) for b in row) for row in g]
            if max(minimal) <= 6:
                # У оставшихся носителей нет ни одной свободной единицы степени.
                assert min(minimal) == 6
                candidates.append(g)
        assert (trees, degree, len(candidates)) == expected
        for k in (3, 4):
            solutions = [g for g in candidates if _viable(g, 5 - k)]
            assert len(solutions) == int(w == 9 and k == 4)
            assert all(len(row) == 6 for g in solutions for row in g)
            assert bound(6, k, w, 1)[0] == (4 if solutions else 5)


def test_latin_counts():
    from research.latin_classes import (
        _action,
        contributions,
        counts,
        direct_three,
        fixed_squares,
        image,
        latin_count,
        latin_squares,
        power,
    )

    for m in (3, 4):
        squares = latin_squares(m)
        for cycles, period, _, fixed in contributions(m):
            _, perm = _action(m, cycles, period)
            direct = 1
            for k in cycles:
                action = power(perm, k)
                direct *= sum(image(t, action) == t for t in squares)
            assert fixed == direct
    assert counts(3) == (654444626054133841920, direct_three())
    assert counts(3)[1] == 1803473947551760
    assert counts(4)[1] == 23684115327043024066415341005373440
    for m, n in ((3, 12), (4, 576), (5, 161280), (6, 812851200)):
        assert latin_count(m) == fixed_squares(tuple(range(3 * m))) == n
