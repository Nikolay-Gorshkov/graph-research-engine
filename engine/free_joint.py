"""Simultaneous diameter witnesses from NIR v12, Appendix В (two groups)."""

from itertools import combinations

from .free_model import Spec

Edge = tuple[int, int]


def _pi(x: int, s: int) -> int:
    m = 2 * s - 1
    return m if x == m else (x + s - 1) % m


def _wheel(s: int, k: int) -> tuple[list[Edge], list[int]]:
    d = 2 * s
    m = d - 1
    edges = [(x, d + _pi(x, s)) for x in range(d)]
    # Retain J_(s-1), ..., J_(2s-2) and add whole factors for extra chords.
    for offset in (0, d):
        for i in range(d - k, m):
            edges.append((offset + m, offset + i))
            edges.extend((offset + (i - j) % m, offset + (i + j) % m) for j in range(1, s))

    def cycle(i: int) -> list[int]:
        return [m, i] + [(i + j) % m for x in range(1, s) for j in (2 * x, -2 * x)]

    # Splice the two cycles at infinity and s-1 (respectively its image).
    left = cycle(s - 1)
    right = cycle(m - 2)
    order = left[1:] + left[:1] + [d + x for x in right]
    pos = [0] * (2 * d)
    for i, x in enumerate(order):
        pos[x] = i
    return edges, pos


def _join(edges: list[Edge], s: int, groups: int, parts: int, quota: int) -> list[Edge]:
    """Copy the preceding graph, then complete quotas between distinct parts."""
    d = 2 * s
    m = d - 1
    size = groups * d
    ext = groups * (parts - 1)
    total = parts * groups
    out = [(u + i * size, v + i * size) for i in range(parts) for u, v in edges]
    dense = quota >= ext
    mate = {}

    def port(i: int, j: int, z: int) -> int:
        r = j if j < i else j - groups  # index after excluding i's part
        return i * d + (2 * (z * m // 6 - r)) % m

    if not dense:
        # Six distinct endpoints per external group give distance at most three.
        for i, j in combinations(range(total), 2):
            if i // groups != j // groups:
                for z, image in enumerate((0, 2, 4, 1, 3, 5)):
                    u, v = port(i, j, z), port(j, i, image)
                    mate[u], mate[v] = v, u
        free = [[x for x in range(i * size, (i + 1) * size) if x not in mate] for i in range(parts)]
        half = len(free[0]) // 2
        for i in range(parts):
            for u, v in zip(free[i][:half], free[(i + 1) % parts][half:]):
                mate[u], mate[v] = v, u
        out.extend((u, v) for u, v in mate.items() if u < v)

    # Interleave the parts. Each offset below total/2 not divisible by parts
    # supplies degree two on groups. Offset one is an even cycle and splits
    # into two perfect matchings, so any remainder below ext is attainable.
    rounds, rem = divmod(quota - (ext if dense else 1), ext)
    offsets = [i for i in range(1, total // 2) if i % parts]
    doubled = set(offsets[-(rem // 2) :]) if rem >= 2 else set()
    for i, j in combinations(range(total), 2):
        if i // groups == j // groups:
            continue
        a, b = sorted((x % groups * parts + x // groups for x in (i, j)))
        delta = min(b - a, total - b + a)
        extra = delta in doubled or (rem % 2 and b == a + 1 and a % 2 == 0)
        count = rounds + int(extra) + int(dense)
        if not count:
            continue
        if dense:
            # The first matching uses pi. Nonzero shifts give disjoint copies.
            perm = [_pi(x, s) for x in range(d)]
        else:
            # Extend the already forbidden partial matching between these groups.
            banned = {x: mate[i * d + x] % d for x in range(d) if mate[i * d + x] // d == j}
            unused = iter(sorted(set(range(d)) - set(banned.values())))
            perm = [banned[x] if x in banned else next(unused) for x in range(d)]
        for shift in range(int(not dense), int(not dense) + count):
            out.extend((i * d + x, j * d + perm[(x + shift) % d]) for x in range(d))
    return out


def joint_edges(p: Spec) -> list[Edge] | None:
    """Return all edges, including each prescribed cycle, for the g=2 family."""
    n, k, w, l, c, m = p.n, p.k, p.w, p.l, p.c, p.m
    s, rest = divmod(n, 4)
    if rest or s < 2 or not s + 1 <= k < 2 * s:
        return None
    a, b = 2 * (w - 1), 2 * w * (c - 1)
    deficit = max(0, n * (w - 1) - l * (2 * k + l))
    if l < a and (s < 6 * a - 4 or not deficit):
        return None
    if c > 1 and (l < a or m < b):
        outside = max(0, n * w * (c - 1) - m * (1 + 2 * k + 2 * l))
        if m < b and s < 6 * b - 4:
            return None
        if deficit + outside <= m * (m - 1) and not (c == 2 and outside):
            return None
    edges, pos = _wheel(s, k)
    if w > 1:
        edges = _join(edges, s, 2, w, l)
    if c > 1:
        edges = _join(edges, s, 2 * w, c, m)
    labels = [i * n + x for i in range(w * c) for x in pos]
    return [(x, y) if x < y else (y, x) for u, v in edges for x, y in [(labels[u], labels[v])]]
