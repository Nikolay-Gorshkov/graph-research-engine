"""Область свободного выбора оснований (§ 1.2–1.3 НИР, редакция 12)."""

from collections.abc import Callable
from dataclasses import dataclass, field

from .verify import validate


@dataclass(frozen=True, slots=True)
class Spec:
    """Параметры колеса, цилиндра или блока. Нет уровня — одна копия и нулевая квота."""

    n: int
    k: int
    w: int = 1
    l: int = 0
    c: int = 1
    m: int = 0

    def __post_init__(self):
        validate(self.n, self.k, self.w, self.l)
        if type(self.c) is not int or type(self.m) is not int:
            raise ValueError("Все параметры должны быть целыми числами")
        if self.c == 1 and self.m == 0:
            return
        if self.w < 2:
            raise ValueError("Для блока нужны цилиндры, W ≥ 2")
        if not (
            self.c >= 2 and 1 <= self.m <= self.n * self.w * (self.c - 1) and self.size * self.m % 2 == 0
        ):
            raise ValueError("Нужно C ≥ 2, 1 ≤ M ≤ NW(C−1) и чётное NWCM")

    @property
    def stage(self) -> int:
        return 3 if self.c > 1 else 2 if self.w > 1 else 1

    @property
    def size(self) -> int:
        return self.n * self.w * self.c

    @property
    def degree(self) -> int:
        return self.k + self.l + self.m


Builder = Callable[[Spec], list[tuple[int, int]] | None]


@dataclass(frozen=True, slots=True)
class Bound:
    """Независимо обоснованные границы для всего допустимого класса."""

    lo: int | None
    hi: int | None
    reason: str
    builder: Builder | None = field(default=None, repr=False, compare=False)
