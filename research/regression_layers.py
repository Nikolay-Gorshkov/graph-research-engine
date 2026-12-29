"""Сверка границ GRE с архивом и независимый перебор четырёх слоёв.

Обоснование полноты каталога приведено в docs/regression_layers.md.
"""

import argparse
import csv
import gzip
import hashlib
import json
import sqlite3
import sys
import time
from collections import Counter
from contextlib import closing
from functools import lru_cache
from itertools import chain, permutations, product
from math import factorial, prod
from pathlib import Path

INPUTS = Path(__file__).resolve().parent / "inputs"
OLD_RULES = frozenset(
    "domain moore dense dual monotone_k anchor repeat capacity supergraph returns far overlap "
    "family segments monotone_l energy implicit".split()
)
# Вывод rules.bound из e8807e4. Включает порядок шагов, значения, версии и параметры.
OLD_DIGEST = "0dd14cc03e8310fc20870c057b0a53f0632d7b6ddb9f53a46acf62757d400aa9"
PRISM = ((0, 2), (1, 4), (3, 5))
BIPARTITE = ((0, 3), (1, 4), (2, 5))


def layers(n, k, w, l, chords, external):
    """Восстанавливает открытые окрестности битовыми масками без engine.verify."""
    adj = [0] * (n * w)

    def edge(x, y):
        assert type(x) is int and type(y) is int and 0 <= x < n * w and 0 <= y < n * w
        assert x != y and not adj[x] & (1 << y)
        adj[x] |= 1 << y
        adj[y] |= 1 << x

    for start in range(0, n * w, n):
        for i in range(n):
            edge(start + i, start + (i + 1) % n)
        for i, j in chords:
            assert type(i) is int and type(j) is int and 0 <= i < n and 0 <= j < n
            edge(start + i, start + j)
    assert all(row.bit_count() == k for row in adj)
    for i, j in external:
        assert i // n != j // n
        edge(i, j)
    assert all(row.bit_count() == k + l for row in adj)
    return adj


def distances(adj, farthest=None):
    """Вычисляет распределение по неупорядоченным парам степенями булевой матрицы."""
    size = len(adj)
    balls = [1 << x for x in range(size)]
    all_seen = (1 << size) - 1
    old = size
    histogram = []
    while old < size * size:
        for i, ball in enumerate(balls):
            if ball == all_seen:
                continue
            while ball:
                bit = ball & -ball
                balls[i] |= adj[bit.bit_length() - 1]
                ball ^= bit
        total = sum(map(int.bit_count, balls))
        assert total > old and (total - old) % 2 == 0
        histogram.append((total - old) // 2)
        old = total
        if farthest is not None:
            u, v = farthest
            assert 0 <= u < size and 0 <= v < size
            assert bool(balls[u] & (1 << v)) == (old == size * size)
    return histogram


def key(row):
    """Возвращает полный ключ P, Q или R."""
    return tuple(int(row[x]) for x in "nkwl") + ((int(row["wheel_id"]),) if "wheel_id" in row else ())


def records():
    """Сверяет входы, графы, оптимальность основания по P и минимумы Q по всем R."""
    tables = {}
    for filename, column, expected in (("atlas.csv", "D", 357), ("R.csv", "D2_H", 5551)):
        with (INPUTS / filename).open(encoding="utf-8-sig") as src:
            for row in csv.DictReader(src):
                ident = key(row)
                assert ident not in tables
                tables[ident] = int(row[column])
                if "wheel_id" in row:
                    assert int(row["D2"]) == tables[ident[:4]]
        assert sum(len(k) == len(ident) for k in tables) == expected

    seen = set()
    minima = {}
    parents = {}
    with (
        (INPUTS / "witness357.jsonl").open(encoding="utf-8") as pq,
        gzip.open(INPUTS / "R_edges.jsonl.gz", "rt", encoding="utf-8") as local,
    ):
        for line in chain(pq, local):
            row = json.loads(line)
            ident = key(row)
            assert ident not in seen and row["D"] == tables[ident], ident
            seen.add(ident)
            n, k, w, l = ident[:4]
            cap = tables[n, k, 1, 0]
            if len(ident) == 5:
                h, e = row["F1"], row["F2"]
                hist = row["distances"]
                minima[ident[:4]] = min(row["D"], minima.get(ident[:4], row["D"]))
                assert parents.setdefault((n, k, ident[4]), h) == h, ident
            else:
                h, e = row["chords"], row["external"]
                hist = [row["pairs"][str(d)] for d in range(1, len(row["pairs"]) + 1)]
            assert len(hist) == row["D"]
            assert distances(layers(n, k, w, l, h, e), row.get("diametral_pair")) == hist, ident
            if w > 1:
                assert len(distances(layers(n, k, 1, 0, h, ()))) == cap, ident
            yield ident, row["D"], cap if w > 1 else None, h if len(ident) == 5 else None
    assert seen == tables.keys()
    assert minima == {i: d for i, d in tables.items() if len(i) == 4 and i[2] > 1}


def regression():
    """Проверяет границы и воспроизводимость всех формульных шагов базовой версии."""
    from engine import evidence, rules

    assert OLD_RULES <= rules.RULES.keys()
    disabled = rules.RULES.keys() - OLD_RULES
    digest = hashlib.sha256()
    stats = {kind: Counter() for kind in "PQR"}
    for ident, expected, cap, h in records():
        kind = "R" if h is not None else "P" if cap is None else "Q"
        args = (*ident[:4], cap, h)
        old, cert = rules.bound(*args, disabled=disabled)
        new, current = rules.bound(*args)
        assert 1 <= old <= new <= expected, (ident, old, new, expected)
        assert all(step["id"] in OLD_RULES for step in cert)
        encoded = json.dumps([ident, cap, h, old, cert], sort_keys=True, separators=(",", ":"))
        digest.update((encoded + "\n").encode())
        task = dict(zip("nkwl", ident[:4], strict=True))
        cache = {}
        for step in chain(cert, current):
            evidence._formula(task, step, h, cap, cache)
        assert max(step["lb"] for step in current) == new
        stats[kind].update(
            rows=1,
            old_equal=int(old == expected),
            new_equal=int(new == expected),
            improved=int(new > old),
            old_steps=len(cert),
        )
        for step in current:
            if step["id"] in disabled:
                stats[kind][step["id"]] += 1
    assert digest.hexdigest() == OLD_DIGEST, "Изменился вывод формул базовой версии e8807e4"
    return dict(sha256=digest.hexdigest(), groups=stats)


def _maps(h):
    """Все перестановки шести вершин, сохраняющие множество внутренних рёбер."""
    edges = (*h, *((i, (i + 1) % 6) for i in range(6)))
    both = set(edges) | {(j, i) for i, j in edges}
    return [p for p in permutations(range(6)) if all((p[i], p[j]) in both for i, j in edges)]


def _rows(profile, auto):
    """Орбиты раскрасок одного слоя по адресату внешнего ребра."""
    colors = tuple(i for i, count in enumerate(profile, 1) for _ in range(count))
    return Counter(min(tuple(row[i] for i in p) for p in auto) for row in sorted(set(permutations(colors))))


def _blocks(a, b, x, y):
    """Все биекции для двух встречных цветов в заданных слоях."""
    first = tuple(6 * a + i for i in range(6) if x[i] == a ^ b)
    second = tuple(6 * b + i for i in range(6) if y[i] == a ^ b)
    assert len(first) == len(second)
    return [tuple(zip(first, p, strict=True)) for p in permutations(second)]


def _within_three(internal, matching):
    """Обход в ширину в полном графе до третьего шага с ранним выходом."""
    partner = [0] * 24
    for block in matching:
        for i, j in block:
            partner[i] = 1 << j
            partner[j] = 1 << i
    for root in range(24):
        reached = frontier = 1 << root
        for _ in range(3):
            new = 0
            while frontier:
                bit = frontier & -frontier
                u = bit.bit_length() - 1
                new |= internal[u] | partner[u]
                frontier ^= bit
            frontier = new & ~reached
            reached |= new
        if reached != (1 << 24) - 1:
            return False
    return True


def _images(edges, local, outer):
    """Образы соединения при заданных переименованиях."""
    for order in outer:
        mapping = [6 * order[a] + local[a][i] for a in range(4) for i in range(6)]
        yield tuple(sorted(tuple(sorted((mapping[x], mapping[y]))) for x, y in edges))


def brute_four(h):
    """Перебирает все внешние паросочетания для (6,3,4,1) с сохранением весов."""
    internal = layers(6, 3, 4, 0, h, ())
    auto = _maps(h)
    pairs = [(a, b) for a in range(4) for b in range(a + 1, 4)]
    checked = labeled = connected = accepted = 0
    winners = set()
    for profile in product(range(7), repeat=3):
        if sum(profile) != 6 or not profile[0] >= profile[1] >= profile[2]:
            continue
        profiles = len(set(permutations(profile)))
        count = profiles * factorial(6) ** 4 // prod(map(factorial, profile)) ** 2
        labeled += count
        if profile == (6, 0, 0):
            continue  # Два несвязанных компонента по два слоя.
        total = 0
        reps = _rows(profile, auto)
        for rows in product(reps, repeat=4):
            weight = profiles * prod(reps[x] for x in rows)
            choices = [_blocks(a, b, rows[a], rows[b]) for a, b in pairs]
            for matching in product(*choices):
                checked += 1
                total += weight
                if _within_three(internal, matching):
                    accepted += weight
                    edges = tuple(chain.from_iterable(matching))
                    # Восстанавливаем все исходные метки без факторизации по Aut(H).
                    for local in product(auto, repeat=4):
                        winners.update(_images(edges, local, permutations(range(4))))
        assert total == count
        connected += total
    assert len(winners) == accepted
    assert labeled == 3 * factorial(6) ** 2 + connected
    classes = set()
    sizes = Counter()
    while winners:
        orbit = set(_images(next(iter(winners)), (range(6),) * 4, permutations(range(4))))
        assert orbit <= winners
        winners.difference_update(orbit)
        sizes[len(orbit)] += 1
        classes.add(min(orbit))
    summary = dict(
        automorphisms=len(auto),
        labeled=labeled,
        connected=connected,
        checked=checked,
        accepted=accepted,
        classes=len(classes),
        orbit_sizes=sizes,
    )
    return summary, classes


def direct_three(h):
    """Выдаёт классы при стандартных лимитах диспетчера без нативного DFS."""
    from engine import six_catalog

    task = dict(n=6, k=3, w=4, l=1, ub=3, kind="R")
    job = dict(t=task, state=b"", h=h, nodes=0, ms=100, limit=64)
    while True:
        batch = six_catalog.batch(job)
        if batch is None:
            return
        for d, e in batch["solutions"]:
            assert d == 3
            yield e
        if batch["done"]:
            return
        job["state"] = batch["state"]


def native_three(h):
    """Перебирает порог включительно через перезапуски C++, сохраняя все ответы."""
    from engine import _native

    state = b""
    result = set()
    nodes = 0
    while True:
        batch = _native.exact(6, 3, 4, 1, h, 3, 500, 101, state, {"all": True})
        nodes += batch["nodes"]
        for d, e in batch["solutions"]:
            assert d == 3 and tuple(e) not in result
            result.add(tuple(e))
        if batch["done"]:
            assert not batch["state"]
            return nodes, result
        assert batch["state"] and state != batch["state"]
        state = batch["state"]


def catalogs():
    """Точное сравнение списков представителей трёх реализаций."""
    reports = {}
    for name, h in (("K3,3", BIPARTITE), ("prism", PRISM)):
        report, brute = brute_four(h)
        direct = list(direct_three(h))
        nodes, native = native_three(h)
        assert len(direct) == len(brute) and set(direct) == brute == native
        for e in brute:
            assert len(distances(layers(6, 3, 4, 1, h, e))) == 3
        reports[name] = dict(report, native_nodes=nodes)
    return reports


def matching_count(n, w):
    """Включения-исключения по рёбрам, лежащим внутри одного слоя."""

    def pairings(m):
        return prod(range(1, m, 2))

    coeff = [1]
    for _ in range(w):
        nxt = [0] * (len(coeff) + n // 2)
        for i, x in enumerate(coeff):
            for j in range(n // 2 + 1):
                nxt[i + j] += x * (-1) ** j * factorial(n) // (factorial(n - 2 * j) * 2**j * factorial(j))
        coeff = nxt
    return sum(c * pairings(n * w - 2 * i) for i, c in enumerate(coeff))


def _clique_bfs(n, w, rows):
    """Поднимает матрицу кратностей на полные слои и проверяет порог четыре."""
    adj = [((1 << n) - 1) << (n * a) for a in range(w) for _ in range(n)]
    cursor = [a * n for a in range(w)]
    for a, row in enumerate(rows):
        for b, count in enumerate(row, a + 1):
            for _ in range(count):
                x, y = cursor[a], cursor[b]
                adj[x] |= 1 << y
                adj[y] |= 1 << x
                cursor[a] += 1
                cursor[b] += 1
    assert all(c == (a + 1) * n for a, c in enumerate(cursor))
    full = (1 << (n * w)) - 1
    for root in adj:
        seen = frontier = root
        for _ in range(3):
            new = 0
            while frontier:
                bit = frontier & -frontier
                new |= adj[bit.bit_length() - 1]
                frontier ^= bit
            frontier = new & ~seen
            seen |= new
            if seen == full:
                break
        if seen != full:
            return False
    return True


def support(n, w, filtered=False):
    """Перебирает N-регулярные мультиграфы W слоёв без петель.

    При filtered=False никаких отсечений по расстояниям до полного задания рёбер нет.
    При filtered=True используем только необходимое сравнение двух завершённых строк.
    """
    assert n * w % 2 == 0
    count = Counter()

    @lru_cache(maxsize=16384)
    def choices(need, rest, tied):
        # tied[j] означает одинаковые префиксы столбцов j и j-1.
        # Перестановка внутри такого блока сохраняет все предыдущие строки.
        def visit(left, i, row, multiplicity, run, repeat):
            if i == len(rest):
                if not left:
                    yield tuple(row), multiplicity, prod(map(factorial, row))
                return
            same = i and tied[i]
            low, high = 0, min(left, rest[i])
            if same:
                if filtered:
                    low = row[-1]
                else:
                    high = min(high, row[-1])
            run = run + 1 if same else 1
            for value in range(low, high + 1):
                copies = repeat + 1 if same and value == row[-1] else 1
                weight = multiplicity * run // copies
                yield from visit(left - value, i + 1, row + [value], weight, run, copies)

        return tuple(visit(need, 0, [], 1, 0, 0))

    def complete(rest, tied, rows, masks, weight, denominator):
        left = sum(rest)
        if max(rest, default=0) * 2 > left:
            return
        if not left:
            count["checked"] += 1
            labeled = weight * factorial(n) ** w // denominator
            if not filtered:
                count["labeled"] += labeled
            if _clique_bfs(n, w, rows):
                count["accepted"] += 1
                if not filtered:
                    count["winners"] += labeled
            return
        a = len(rows)
        for row, factor, divisor in choices(rest[0], rest[1:], tied[1:]):
            prior = masks
            if filtered:
                # Один слой минимальной степени опоры можно поставить первым.
                mask = sum((v > 0) << b for b, v in enumerate(row, a + 1))
                mask |= sum(((m >> a) & 1) << i for i, m in enumerate(masks))
                if masks and mask.bit_count() < masks[0].bit_count():
                    continue
                if any(not (mask >> j & 1) and m & ~mask and mask & ~m for j, m in enumerate(masks)):
                    continue
                prior = masks + [mask]
            nxt = tuple(r - c for r, c in zip(rest[1:], row, strict=True))
            ties = tuple(t and x == y for t, x, y in zip(tied[1:], row, (0,) + row))
            complete(nxt, ties, rows + [row], prior, weight * factor, denominator * divisor)

    complete((n,) * w, (True,) * w, [], [], 1, 1)
    choices.cache_clear()
    if not filtered:
        assert count["labeled"] == matching_count(n, w)
    return dict(
        n=n,
        w=w,
        filtered=filtered,
        checked=count["checked"],
        accepted=count["accepted"],
        **{k: count[k] for k in ("labeled", "winners") if not filtered},
    )


def supports():
    """Сопоставляет нижнюю границу GRE с достижимостью на полных слоях."""
    from engine import rules

    details = []
    for n, last in ((4, 10), (5, 8), (6, 13)):
        for w in range(4, last + 1):
            if n * w % 2:
                continue
            filtered = n == 6 and w >= 9
            summary = support(n, w, filtered)
            if not filtered:
                assert bool(support(n, w, True)["accepted"]) == bool(summary["accepted"])
            summary["lb"] = rules.bound(n, n - 1, w, 1, 1)[0]
            assert bool(summary["accepted"]) == (summary["lb"] <= 4), summary
            details.append(summary)
    return details


def benchmark():
    """Сравниваемый участок от первого exact через все публикации до complete."""
    from engine import archive, audit, planner, solver

    with (INPUTS / "witness357.jsonl").open(encoding="utf-8") as src:
        source = next(r for r in map(json.loads, src) if key(r) == (6, 3, 4, 1))
    initial = solver.verified(6, 3, 4, 1, source["chords"], source["external"], 3)
    assert initial[0] == PRISM
    cfg = planner.validate_config(dict(strategy="catalog", engine="exact", seed=42, batch=64))
    with closing(sqlite3.connect(":memory:")) as db:
        db.row_factory = sqlite3.Row
        db.execute("PRAGMA foreign_keys=ON")
        db.executescript(archive.SCHEMA)
        db.execute("INSERT INTO sessions(id,started,status) VALUES(1,'test','running')")
        ref = archive.remember(db, 6, 3, PRISM, 2)
        t = archive.ensure(db, 1, 6, 3, 4, 1, ref)
        archive.publish(db, 1, t, [initial], "контроль", 0, {})
        assert t["proved"] and not t["complete"]
        packets = nodes = 0
        start = time.perf_counter()
        while not t["complete"]:
            job = solver.prepare(db, 1, t, cfg, 100)
            assert job["key"] == "exact"
            out = solver.work(job)
            nodes += out["stats"]["nodes"]
            packets += 1
            solver.commit(db, 1, job, out)
            t = archive.task(db, t["id"])
        elapsed = time.perf_counter() - start
        assert t["graphs"] == 885 and audit.audit(db)["graphs"] == 885
        return dict(nodes=nodes, packets=packets, classes=t["graphs"], seconds=round(elapsed, 6))


def main():
    """Запускает независимые проверки, без записи в базу или исходные таблицы."""
    if not __debug__:
        raise RuntimeError("Нельзя отключать assert")
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--baseline", type=Path, help="Сверить старые выводы из распакованного e8807e4")
    parser.add_argument("--full", action="store_true", help="Повторить полный перебор призм и мультиграфов")
    parser.add_argument("--benchmark", type=int, default=0, help="Число повторов публикации каталога")
    args = parser.parse_args()
    if args.full and args.baseline:
        parser.error("Полный перебор использует новые модули, запустите отдельно от --baseline")
    repo = args.baseline.resolve() if args.baseline else INPUTS.parent.parent
    if args.baseline:
        assert (repo / "engine" / "rules.py").is_file()
    sys.path.insert(0, str(repo))
    from engine import rules

    assert Path(rules.__file__).resolve().parent.parent == repo
    if args.baseline:
        assert set(rules.RULES) == OLD_RULES
    result = dict(archive=regression())
    if args.full:
        result.update(catalogs=catalogs(), supports=supports())
    if args.benchmark:
        from engine import _native

        assert Path(_native.__file__).resolve().parent.parent == repo
        result.update(benchmark=[benchmark() for _ in range(args.benchmark)])
    print(json.dumps(result, indent=2, sort_keys=True))


if __name__ == "__main__":
    main()
