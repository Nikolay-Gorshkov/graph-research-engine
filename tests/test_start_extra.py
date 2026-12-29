"""Проверка расширений полевых графов и коротких циклических базисов."""

import pytest

from engine import _native


def _start(n, k, steps=0, state=b"", seed=20261229, **options):
    return _native.search(n, k, 1, 0, [], [], 0, 0, 0, seed, state, dict(steps=steps, **options))


def _verify(n, k):
    """Восстанавливает все смежности и проверяет каждую пару без функций GRE."""
    result = _start(n, k)
    chords = result["chords"]
    assert not result["steps"] and not result["external"]
    assert result["diameter"] == 2 and k < n - 1
    assert len(chords) == n * (k - 2) // 2
    adj = [[(i - 1) % n, (i + 1) % n] for i in range(n)]
    for x, y in chords:
        assert 0 <= x < y < n
        adj[x].append(y)
        adj[y].append(x)
    rows = []
    for i, row in enumerate(adj):
        assert len(row) == len(set(row)) == k and i not in row
        rows.append((1 << i) | sum(1 << x for x in row))
    full = (1 << n) - 1
    for i, row in enumerate(adj):
        reached = rows[i]
        for j in row:
            reached |= rows[j]
        assert reached == full


@pytest.mark.parametrize("q,s", [(7, 7), (8, 9), (9, 3), (11, 9), (16, 26), (23, 60), (29, 56), (61, 313)])
def test_projective_extension(q, s):
    """Включает конец периода, неполные периоды и предел 4096 вершин."""
    n = q * q + q + 1 + s
    k = q + 1 + 2 * ((s + q) // (q + 1))
    _verify(n, k + n * k % 2)


@pytest.mark.parametrize(
    "n,k", [(74, 9), (84, 12), (106, 13), (1241, 44), (2026, 50), (2654, 57), (4096, 71)]
)
def test_below_uniform_budget(n, k):
    """Меньшая квота, чем по оценке двух новых соседей за период."""
    _verify(n, k)


@pytest.mark.parametrize("n,k", [(51, 8), (52, 9), (130, 14), (163, 14), (1712, 46), (2811, 60)])
def test_row_extension(n, k):
    """Проверяет одиночную копию, пару, длинный путь и поля составного порядка."""
    _verify(n, k)


@pytest.mark.parametrize(
    "n,k", [(26, 6), (27, 6), (36, 7), (47, 8), (60, 9), (75, 10), (109, 12), (127, 14)]
)
def test_cyclic_cover(n, k):
    """Для обеих чётностей проверяет замену петель и выделенный цикл."""
    _verify(n, k)


@pytest.mark.parametrize("n,k", [(108, 12), (108, 13), (147, 14), (147, 16)])
def test_difference_certificates(n, k):
    """По обе стороны границы 128 проверяет покрытие и достройку степеней."""
    _verify(n, k)


@pytest.mark.parametrize(
    "q,first,last,k", [(16, 297, 300, 20), (19, 423, 433, 24), (27, 854, 867, 34), (29, 970, 972, 36)]
)
def test_additional_prefixes(q, first, last, k):
    """Проверяет все новые префиксы, включая дугу Даскалова и обход с шагом три."""
    assert q * q + q + 1 < first <= last
    for n in range(first, last + 1):
        _verify(n, k)


@pytest.mark.parametrize("r", range(3, 19))
def test_three_square_groups(r):
    """В диапазоне четырёх слоёв покрыты все r, включая составные 6, 10, 12, 14, 15, 18."""
    _verify(3 * r * r, 2 * r)


@pytest.mark.parametrize(
    "n,k", [(26, 6), (51, 8), (74, 9), (94, 12), (108, 12), (147, 14), (300, 20), (507, 26)]
)
def test_explicit_and_resume(n, k):
    """Явный режим не подменяется. Восстановление не меняет траекторию."""
    assert _start(n, k, start="cyclic")["diameter"] > 2
    full = _start(n, k, 73, restart=13)
    first = _start(n, k, 41, restart=13)
    last = _start(n, k, 32, restart=13, state=first["state"], seed=42)
    assert first["steps"] + last["steps"] == full["steps"] == 73
    assert last["state"] == full["state"]
