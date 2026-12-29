"""Полная проверка конечных сертификатов без поиска графов."""

from engine import free_wheel_two as two
from engine.free_model import Spec
from engine.free_wheel import _singer_marks
from engine.free_witness import check_graph


def _check(n, k):
    cert = two.chords(n, k)
    assert cert is not None
    cert.extend((x, (x + 1) % n) for x in range(n))
    assert check_graph(Spec(n, k), cert) == 2


def test_cyclic_certificates():
    for m, (a, b, steps, opposite) in two._CYCLIC.items():
        assert steps[:2] == (0, 1)
        assert not opposite or m % 2 == 0
        extra = {m // 2} if opposite else set()
        left, right = [{0} | extra | {sign * x % m for x in side for sign in (-1, 1)} for side in (a, b)]
        full = set(range(m))
        diff = {(x - y) % m for x in steps for y in steps}
        for part in (left, right):
            assert {(x + y) % m for x in part for y in part} | diff == full
        assert {(x + y) % m for x in steps for y in left | right} == full


def test_precompletion():
    # Каждый набор параметров дополнения Y и все допустимые степени.
    for n in range(30, 265):
        for k in range(3, 21):
            if not two.applicable(n, k):
                assert two.chords(n, k) is None
                continue
            if (plan := two._plan(n, k)) and n != 147 and not (k == 17 and 185 <= n <= 207):
                rows = two._rows(*plan)
                need = [k - len(row) for row in rows]
                assert min(need) >= 0
                assert not sum(need) or sum(need) > 2 * (k + 1) * max(need)
                for x, row in enumerate(rows):
                    assert (x + 1) % n in row
                    assert len(set().union(row, *(rows[y] for y in row))) == n
            _check(n, k)


def test_polarity():
    for q in (8, 16, 32, 64):
        v = q * q + q + 1
        marks = _singer_marks(q)
        sums = {2 * x % v for x in marks}
        assert len({(x - y) % v for x in marks for y in marks}) == v
        assert len({(x - y) % v for x in sums for y in marks}) == v
        assert two.applicable(v + 1, q + 1)
        _check(v + 1, q + 1)
    marks = _singer_marks(13)
    for i in range(183):
        assert sum((2 * x - i) % 183 in two._ARC for x in marks) <= 3 + int(i in marks)


def test_no_claim_outside_domain():
    for n, k in [(29, 6), (30, 5), (32, 5), (42, 7), (50, 6), (242, 16), (242, 241), (199, 17)]:
        assert not two.applicable(n, k)
        assert two.chords(n, k) is None
