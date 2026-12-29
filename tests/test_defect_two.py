"""Проверка точного диапазона опубликованного запрета на дефект два."""

from engine import rules


def test_defect_two():
    for k in range(3, 53):
        n = k * k - 1
        lb, cert = rules.bound(n, k)
        assert any(p["id"] == "defect_two" for p in cert) == (6 <= k <= 50)
        assert lb == (3 if 6 <= k <= 50 else 2)
        assert rules.bound(n, k, disabled=("defect_two",))[0] == 2
    # У цилиндра 16·3=48 с полной степенью 7 это единственный запрет.
    assert rules.bound(16, 3, 3, 4, disabled=("defect_two",))[0] == 2
    lb, cert = rules.bound(16, 3, 3, 4)
    assert lb == 3 and any(p["id"] == "defect_two" for p in cert)
    # При 12·4=48 та же граница уже следует из returns и overlap.
    base = rules.bound(12, 4, 4, 3, disabled=("defect_two",))
    assert base[0] == 3 and rules.bound(12, 4, 4, 3) == base
    assert not any(p["id"] == "defect_two" for p in rules.bound(50, 7)[1])
