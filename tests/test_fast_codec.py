"""Контроль плотных колёс GRE1 и точного повторного использования окрестностей."""

import hashlib
from itertools import combinations

import pytest

from engine import codec, verify


def _wheel(n, k):
    return tuple(
        (a, b)
        for a, b in combinations(range(n), 2)
        if 1 < min(b - a, n + a - b) <= k // 2 or (k % 2 and b - a == n // 2)
    )


@pytest.mark.parametrize(
    "n,k,code,key",
    [
        (128, 64, 3, "5083946d9edce29af2f61dd0cd852487"),
        (128, 65, 131, "63602708ae1a74a3e675fe68c442f6b9"),
        (64, 60, 130, "103df1e67273be85cfaed961924f5fe5"),
        (64, 62, 133, "a2cda895cee662ac1c45cf04af016983"),
        (64, 63, 128, "4aa39b5675e07980a14d146d7d087ba2"),
    ],
)
def test_dense_wire(n, k, code, key):
    """Контрольные байты до сжатия взяты из 8471722."""
    h = _wheel(n, k)
    reverse = [(v, u) for u, v in reversed(h)]
    raw = codec.pack(n, k, 1, 0, reverse, compress=False)
    assert raw[2] == code and hashlib.sha256(raw).hexdigest()[:32] == key
    for blob in (raw, codec.pack(n, k, 1, 0, h)):
        assert codec.unpack(n, k, 1, 0, blob) == h
        assert codec.unpack(n, k, 1, 0, blob) == h
        with pytest.raises(ValueError):
            codec.unpack(n, k, 1, 0, blob[:3] + b"\0" + blob[3:])
    for edge in ((0, 0), (0, n - 1), (2, 1), (-1, 2), (1, n), h[1][::-1]):
        with pytest.raises(ValueError):
            codec.pack(n, k, 1, 0, (edge, *h[1:]))


def test_canonical_complement_and_cache():
    """Допустимая старая кодировка и изменяемый буфер не отменяют строгую проверку."""
    h = _wheel(64, 62)
    ids = list(codec.indices(64, 1, h))
    legacy = b"G1\x01" + b"".join(i.to_bytes(2, "big") for i in ids)
    assert codec.unpack(64, 62, 1, 0, legacy, legacy=True) == h
    with pytest.raises(ValueError, match="Ненормальная"):
        codec.unpack(64, 62, 1, 0, legacy)
    blob = bytearray(codec.pack(64, 62, 1, 0, h))
    assert codec.unpack(64, 62, 1, 0, blob) == h
    blob[2] ^= 128
    with pytest.raises(ValueError):
        codec.unpack(64, 62, 1, 0, blob)


@pytest.mark.parametrize("k,w", [(47, 3), (46, 4), (32, 5), (34, 14)])
def test_layer_balls(k, w):
    """Сверяем все показатели, включая свидетеля, с обходом из каждой вершины."""
    n = 48
    h = _wheel(n, k)
    e = [(a * n + i, ((a + 1) % w) * n + (i + a) % n) for a in range(w) for i in range(n)]
    full = codec.all_edges(n, w, h, e)
    adj = [set() for _ in range(n * w)]
    for a, b in full:
        adj[a].add(b)
        adj[b].add(a)
    assert verify.rebuild(n, k, w, 2, h, e, full) == adj
    expected = verify.metrics(adj)
    actual = verify.check(n, k, w, 2, iter(h), reversed(e))
    assert actual.pop("chord_lengths") == verify.check(n, k, 1, 0, h)["chord_lengths"]
    assert actual == expected
    with pytest.raises(ValueError):
        verify.rebuild(n, k, w, 2, h, e, full[:-1])
    for checker in (verify.rebuild, verify.check):
        with pytest.raises(ValueError):
            checker(n, k, w, 2, (h[1][::-1], *h[1:]), e)
        with pytest.raises(ValueError):
            checker(n, k, w, 2, h, e[:-1])
        with pytest.raises(ValueError):
            checker(n, k, w, 2, h, [(False, n), *e[1:]])


def test_complete_plan_and_disconnected_layers():
    n = 64
    rows = [(1 << n) - 1 - (1 << i) for i in range(n)]
    operations, roots = verify._unions(rows, n)
    assert len(operations) == n - 1 and len(set(roots)) == 1
    e = [(a + i, a + n + i) for a in (0, 2 * n) for i in range(n)]
    with pytest.raises(ValueError, match="Несвязный"):
        verify.check(n, n - 1, 4, 1, _wheel(n, n - 1), e)


@pytest.mark.parametrize("n,k", [(4, 3), (16, 8), (96, 95), (98, 49), (128, 127)])
def test_dense_witness(n, k):
    """Сохраняется выбор последней вершины у обоих алгоритмов обхода."""
    h = _wheel(n, k)
    for w, l in ((1, 0), (2, n - k), (2, n)):
        e = [(a, n + (a + s) % n) for a in range(n) for s in range(l)]
        args = n, k, w, l, h, e
        expected = verify.metrics(verify.rebuild(*args))
        actual = verify.check(*args)
        del actual["chord_lengths"]
        assert actual == expected


def test_dense_suite():
    from research import compare_speed as speed

    assert not speed.CASES.keys() & speed.DENSE_CASES.keys()
    plan = list(speed.schedule(speed.DENSE_CASES, 2))
    assert len(plan) == 4 * len(speed.DENSE_CASES)
    for name, mode, _, _, _ in plan:
        assert mode == ("internal" if speed.DENSE_CASES[name][2] > 12 else "start")
    row = dict(name="control5", mode="start", status="MINIMUM", cap=2, lb=3, ub=3, graph="g")
    row.update(ns=2, p_ns=1, q_ns=1, records="a")
    base = dict(row, version="base")
    other = dict(row, version="candidate", records="b")
    (summary,) = speed.summarize([base, other])
    assert summary["same_graph"] and not summary["same_records"]
    with pytest.raises(ValueError):
        speed.stable([base, dict(base, records="b")])
