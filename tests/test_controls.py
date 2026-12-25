"""Контрольные серии из записки 06. Свидетель и граница проверяются раздельно."""

from math import comb

import pytest

from engine import _native, rules, verify


def construct(n, k, w=1, l=0, h=(), e=(), **options):
    r = _native.search(n, k, w, l, h, e, 0, 0, 0, 613, b"", options)
    assert r["steps"] == 0
    if h:
        assert r["chords"] == list(h)
    info = verify.check(n, k, w, l, r["chords"], r["external"], expected=r["diameter"])
    assert sum(info["distances"].values()) == comb(n * w, 2)
    assert info["distances"][1] == n * w * (k + l) // 2
    return r


@pytest.mark.parametrize("l", range(1, 26))
def test_25_all_external_degrees(l):
    n, k = 25, 4
    wheel = construct(n, k)
    h = wheel["chords"]
    assert rules.bound(n, k)[0] == wheel["diameter"] == 3
    assert {v for u, v in h if u == 0} == {7, 18}
    lb, _ = rules.bound(n, k, 2, l, cap=wheel["diameter"])
    fixed_lb, fixed_proofs = rules.bound(n, k, 2, l, cap=wheel["diameter"], h=h)
    e = _native.affine(n, h, l, 2 if l >= 6 else 3, 1_200_000)
    assert len(e) == n * l
    ub = construct(n, k, 2, l, h, e)["diameter"]
    assert lb <= fixed_lb <= ub
    if l <= 3:
        assert lb == ub == 3
    elif l >= 6:
        assert lb == ub == 2
    else:
        # Две открытые общие задачи. Вычисленный пример даёт лишь верхнюю границу.
        assert 2 <= lb <= ub <= 3
        if l == 4:
            # Запрет применим строго к выбранному колесу. Вручную восстанавливаем
            # дальние пары и две стороны неравенства по целочисленному вектору.
            assert fixed_lb == ub == 3
            proof = next(p for p in fixed_proofs if p["id"] == "energy")
            adj = verify.rebuild(n, k, 1, 0, h)
            far = [
                (i, j)
                for i in range(n)
                for j in range(i + 1, n)
                if i not in adj[j] and not (adj[i] & adj[j])
            ]
            vector = proof["vector"]
            assert len(vector) == n and len(far) == 150
            left = sum((vector[i] - vector[j]) ** 2 for i, j in far)
            right = l * l * sum(x * x for x in vector)
            assert proof["left"] == left > right == proof["right"]


FAMILY = [
    (k, l) for k in range(8, 41) for l in ((2, 3, 4) if k in (8, 9, 10, 11, 12, 16) else (2 + k % 3,))
]


@pytest.mark.parametrize("k,l", FAMILY)
def test_two_rows_and_independent_overlap(k, l):
    n = 4 * k + 6
    wheel = construct(n, k, start="two_rows")
    assert rules.bound(n, k)[0] == wheel["diameter"] == 2
    cylinder = construct(n, k, 3, l, wheel["chords"])
    # Проверяем оценку через перекрытия без прямого обращения к правилу семейства.
    lb, cert = rules.bound(n, k, 3, l, cap=wheel["diameter"], disabled=("family",))
    assert lb == cylinder["diameter"] == 3
    if l == 4:
        overlap = next(p for p in cert if p["id"] == "overlap")
        assert overlap["cover"] == 8 * k + 8 < 2 * n
        assert all(p["id"] != "returns" for p in cert)


@pytest.mark.parametrize("n", (4, 5, 6, 8, 9, 12, 17, 25))
def test_dense_bounds(n):
    for k in range(max(3, n // 2), n):
        if n * k % 2:
            continue
        wheel = construct(n, k, start="random")
        expected = 1 if k == n - 1 else 2
        lb, cert = rules.bound(n, k)
        assert any(p["id"] == "dense" for p in cert)
        assert lb == wheel["diameter"] == expected
        for l in {n - k, n}:
            expected = 1 if k + l == 2 * n - 1 else 2
            lb, cert = rules.bound(n, k, 2, l, cap=wheel["diameter"])
            assert any(p["id"] == "dense" for p in cert)
            assert lb == construct(n, k, 2, l, wheel["chords"])["diameter"] == expected


def test_reject_one_changed_copy_even_with_all_degrees_correct():
    n = 6
    p = [(0, 2), (1, 4), (3, 5)]
    q = [(0, 3), (1, 4), (2, 5)]
    e = [(i, i + n) for i in range(n)]
    cycle = [(i, (i + 1) % n) for i in range(n)]

    def full(h):
        return cycle + p + e + [(n + i, n + j) for i, j in cycle + h]

    verify.check(n, 3, 2, 1, p, e, full=full(p))
    with pytest.raises(ValueError):
        verify.check(n, 3, 2, 1, p, e, full=full(q))
    with pytest.raises(ValueError):
        verify.check(n, 3, 2, 1, p, e, full=full(p)[1:])


def test_reject_broken_matching_and_disconnected_layers():
    h = [(0, 2), (1, 3)]
    for e in ([(0, 4), (1, 4), (2, 6), (3, 7)], [(0, 4), (4, 0), (2, 6), (3, 7)]):
        with pytest.raises(ValueError):
            verify.check(4, 3, 2, 1, h, e)
    disconnected = [(i, i + 4) for i in (*range(4), *range(8, 12))]
    with pytest.raises(ValueError):
        verify.check(4, 3, 4, 1, h, disconnected)
