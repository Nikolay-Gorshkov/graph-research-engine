"""Проверка точного диапазона опубликованного запрета на дефект два."""

from engine import rules


def test_defect_two():
    for k in range(3, 53):
        n = k * k - 1
        lb, cert = rules.bound(n, k)
        assert any(p["id"] == "defect_two" for p in cert) == (6 <= k <= 50)
        assert lb == (3 if 6 <= k <= 50 else 2)
        assert rules.bound(n, k, disabled=("defect_two",))[0] == 2
    assert any(p["id"] == "defect_two" for p in rules.bound(12, 4, 4, 3)[1])
    assert not any(p["id"] == "defect_two" for p in rules.bound(50, 7)[1])
