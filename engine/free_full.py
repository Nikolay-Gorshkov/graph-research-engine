"""Optimal blocks of two cylinders, each with two complete layers (§4.2).

For M=1 the cross edges form a bijection f. Vertices u and f(v), u != v,
are within two steps exactly when u,v or f(u),f(v) are adjacent. In one
cylinder only opposite layers can contain a nonedge. Give these layers
the same partition and join them inside each part by shifts 0,...,L-1.

For N <= 4L choose parts of sizes between L and 2L. One part suffices
when N <= 2L. On the first part f reflects indices as -x and -y-1 in
the two layers. On the second it exchanges layers, sending x to x and
y to y+1. Both operations take the difference d=y-x to -d-1, so a
nonedge inside a part of size t has image difference t-1-d < L.
Nonedges between parts map into a single complete layer.

For N > 4L the same reflection on one part leaves a nonedge at d=L
nonadjacent. Three steps suffice via the partner in the other cylinder.
Two steps are impossible for *any* bijection: partition one layer by
the image layer. A class of size >= N/2 has an opposite-layer class
with images in the other layer (of equal size by bijectivity). Each
vertex can cover at most 2L members of this opposite class.

For M >= 2 a neighbour in each opposite layer always suffices.
"""

from itertools import repeat

from .free_model import Spec


def _interval(edges, u, base, start, count, size):
    """Append a cyclic interval in numerical order, including wraparound."""
    end = start + count
    if end > size:
        edges.extend(zip(repeat(u), range(base, base + end - size)))
        end = size
    edges.extend(zip(repeat(u), range(base + start, base + end)))


def full_edges(p: Spec) -> list[tuple[int, int]] | None:
    """Emit the complete witness in lexicographic order in O(N²) time."""
    n = p.n
    if p.k != n - 1 or p.w != 2 or p.c != 2:
        return None

    cut = n // 2 if p.m == 1 and 2 * p.l < n <= 4 * p.l else n
    edges = []
    for u in range(4 * n):
        layer, x = divmod(u, n)
        end = (layer + 1) * n
        edges.extend(zip(repeat(u), range(u + 1, end)))
        offset, size = (0, cut) if x < cut else (cut, n - cut)
        local = x - offset
        if layer % 2 == 0:
            _interval(edges, u, end + offset, local, p.l, size)
        if layer >= 2:
            continue

        if p.m >= 2:
            # Each layer receives ceil(M/2) shifts from its counterpart
            # and floor(M/2) from the other layer.
            for other in (0, 1):
                count = (p.m + (layer == other)) // 2
                _interval(edges, u, (2 + other) * n, x, count, n)
        elif offset == 0:
            edges.append((u, (2 + layer) * n + (-local - layer) % size))
        else:
            edges.append((u, (3 - layer) * n + offset + (local + layer) % size))
    return edges
