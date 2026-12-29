"""Независимая сверка критерия покрытия для произвольных факторов из § 3 docs/ring_gap.md."""

from research import ring_gap


def test_covering_by_residues():
    """Вычисляет индекс покрытия через присоединённую матрицу, без сведения базиса."""
    count = 0
    for d in range(2, 18):
        r, h = d // 2, (d + 1) // 2
        tile = [(x, y) for x in range(-r, h) for y in range(1 - h, r + 1) if 1 - h <= y - x <= r]
        for p in range(1, d + 1):
            for q in range(p // 2 + 1):
                for a in range(p):
                    for b in range(1, d + 2):
                        m = p * b - q * a
                        if 4 * m < 3 * p * p:
                            continue
                        # Разность точек лежит в решётке тогда и только тогда,
                        # когда обе её координаты в базисе (p,q), (a,b) целые.
                        residues = {((b * x - a * y) % m, (p * y - q * x) % m) for x, y in tile}
                        assert ring_gap._covers(d, p, q, a, b) == (len(residues) == m)
                        count += 1
    assert count == 32_075
