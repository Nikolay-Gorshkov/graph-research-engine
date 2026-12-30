"""Специальное исключение диаметра два требует законченного обхода."""

from time import monotonic

import pytest

from engine import _native, free_minimum, free_sat
from engine.free_model import Spec

FIVE = Spec(6, 3, 5, 3)


def test_native_repeats_respects_deadline():
    assert not _native.free_repeats_verified(0.0)
    assert not _native.free_repeats_verified(0.001)
    assert free_minimum._threshold(FIVE, 2, monotonic() - 1)[:2] == ("UNKNOWN", None)


@pytest.mark.parametrize("missing", [False, True])
def test_unconfirmed_repeats_uses_general_solver(monkeypatch, missing):
    if missing:
        monkeypatch.delattr(_native, "free_repeats_verified")
    else:
        monkeypatch.setattr(_native, "free_repeats_verified", lambda seconds: False)
    unknown = ("UNKNOWN", None, "нет решения")
    monkeypatch.setattr(free_sat, "decide", lambda *args: unknown)
    from engine import free_fallback

    monkeypatch.setattr(free_fallback, "decide", lambda *args: unknown)
    assert free_minimum._threshold(FIVE, 2, None)[:2] == ("UNKNOWN", None)


def test_repeats_cannot_raise_bound_on_timeout(monkeypatch):
    # Даже если проверка вернулась после срока с положительным ответом.
    ticks = iter([1.0, 3.0])
    monkeypatch.setattr(free_minimum, "monotonic", lambda: next(ticks))
    monkeypatch.setattr(_native, "free_repeats_verified", lambda seconds: seconds == 1.0)
    assert free_minimum._threshold(FIVE, 2, 2.0)[:2] == ("UNKNOWN", None)
