"""Feasible upper bounds for the three unconstrained choices of base graph.

The cycle in each wheel and a spanning path between copies survive all
switches. A copy is duplicated only after all its own switches are finished.
The number of attempts stays bounded even when no switch can succeed.
"""

from collections.abc import Iterator
from random import Random

from .free_model import Spec
from .free_wheel import wheel_chords

Edge = tuple[int, int]


def _edge(u: int, v: int) -> Edge:
    return (u, v) if u < v else (v, u)


def _switch(edges: list[Edge], keep: int, width: int, size: int, rng: Random) -> None:
    """Rewire only edges[keep:], never joining vertices of the same copy."""
    count = len(edges)
    if count - keep < 2:
        return
    present = set(edges)
    for _ in range(min(3 * (count - keep), 5 * size)):
        i, j = rng.randrange(keep, count), rng.randrange(keep, count)
        if i == j:
            continue
        a, b = edges[i]
        c, d = edges[j]
        if rng.getrandbits(1):
            c, d = d, c
        if a // width == c // width or b // width == d // width:
            continue
        x, y = _edge(a, c), _edge(b, d)
        if x in present or y in present:
            continue
        present.remove(edges[i])
        present.remove(edges[j])
        present.update((x, y))
        edges[i], edges[j] = x, y


def _links(p: int, t: int, h: int, rng: Random, mix: bool) -> list[Edge]:
    """Join t copies of size p with h new neighbours per vertex.

    With h >= t-1 the unmixed construction reaches every other copy from
    each vertex. For complete wheels this attains cylinder diameter <= 2.
    """
    size = p * t
    # Permute only the ports for new edges. Earlier copies remain identical.
    ports = [list(range(g * p, (g + 1) * p)) for g in range(t)]
    for row in ports:
        rng.shuffle(row)
    if h == 1:
        # Pair row 2j with row 2j+1 by a nonzero shift of copies. The first
        # pair of rows links consecutive copies. A lone row forces t even.
        edges = [
            _edge(ports[g][2 * j], ports[(g + 1 + j % (t - 1)) % t][2 * j + 1])
            for j in range(p // 2)
            for g in range(t)
        ]
        if p % 2:
            edges.extend(_edge(ports[g][-1], ports[g + t // 2][-1]) for g in range(t // 2))
    else:
        # Give every pair of copies full disjoint perfect matchings. For
        # the remainder each cyclic distance d adds two neighbours, except
        # the half-turn for even t, which adds just one. Distance 1 goes
        # first, with one edge for each consecutive pair before any repeats.
        full, rem = divmod(h, t - 1)
        edges = []
        for d in range(1, t // 2 + 1):
            opposite = 2 * d == t
            count = full + int(d <= rem // 2 or (opposite and rem % 2))
            half = t % 2 and rem % 2 and d == rem // 2 + 1
            if not count and not half:
                continue
            pairs = [(ports[g], ports[(g + d) % t]) for g in range(t // 2 if opposite else t)]
            edges.extend(
                _edge(a[x], b[(x + s) % p]) for s in range(count) for x in range(p) for a, b in pairs
            )
            if half:
                # Odd t and rem force even p. For the last neighbour use
                # unused shift -1 on even ports. All odd ports receive one.
                edges.extend(_edge(a[x], b[x - 1]) for x in range(0, p, 2) for a, b in pairs)
    if mix and h < p * (t - 1):
        _switch(edges, t - 1, p, size, rng)
    return edges


def _wheel(n: int, k: int, rng: Random, mix: bool) -> list[Edge]:
    steps = list(range(2, (n + 1) // 2))
    rng.shuffle(steps)
    edges = [_edge(i, (i + s) % n) for s in [1, *steps[: k // 2 - 1]] for i in range(n)]
    if k % 2:
        edges.extend((i, i + n // 2) for i in range(n // 2))
    if mix and k < n - 1:
        _switch(edges, n, 1, n, rng)
    return edges


def candidates(p: Spec) -> Iterator[list[Edge]]:
    """Yield at most six distinct, complete witnesses in global numbering."""
    seen: set[tuple[Edge, ...]] = set()
    for trial in range(6):
        rng = Random(trial)
        mix = trial not in (0, 3)
        if trial == 0:
            edges = [_edge(i, (i + 1) % p.n) for i in range(p.n)]
            edges.extend(wheel_chords(p.n, p.k))
        else:
            edges = _wheel(p.n, p.k, rng, mix)
        for width, copies, quota in ((p.n, p.w, p.l), (p.n * p.w, p.c, p.m)):
            if copies > 1:
                edges = [
                    (u + offset, v + offset) for offset in range(0, copies * width, width) for u, v in edges
                ]
                # With quota 1 the cyclic shifts cover every pair of copies
                # if width >= copies-1. Otherwise a long ring of copies can
                # dominate the diameter, so try switches from the outset.
                covers = quota >= copies - 1 or (quota == 1 and width >= copies - 1)
                mix_links = mix or (trial == 0 and not covers)
                edges.extend(_links(width, copies, quota, rng, mix_links))
        edges.sort()
        key = tuple(edges)
        if key not in seen:
            seen.add(key)
            yield edges
        if p.degree == p.size - 1:
            return
