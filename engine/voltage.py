"""Циклические подъёмы внешней степени два.

Пусть p — перестановка 0..N-1, s_i — ненулевые вычеты по модулю W.
Ориентируем переход (a,i) → (a+s_i,p(i)). У каждой вершины ровно
один вход и выход. Если встречных пар нет, забывание ориентации
даёт простой граф с внешней степенью два. Перенос всех слоёв на один
сохраняет переходы и копии H, поэтому для проверки порога достаточно
N источников в слое 0. Пространство до проверки повторов содержит
N! (W-1)^N вариантов. Такой подкласс может не содержать оптимума.

Для N=14, K=4, W=6 найденный пример проверяется независимо от отжига.
Основание имеет диаметр 2, что оптимально по неполноте. Цилиндр
6-регулярен, за два шага видны не более 37 из 84 вершин. Проверка
всех путей даёт диаметр 3 и тем самым точное Q. Параметры p и s
применимы только в исходной нумерации основания со стартовыми хордами.
"""

from functools import lru_cache

from . import _native, rules, verify


def applies(n, k, w, l):
    """Точное совпадение с сохранённой конструкцией."""
    return (n, k, w, l) in ((14, 4, 6, 2), (16, 5, 6, 2))


@lru_cache(maxsize=2)
def example(n=14):
    """Выдаёт одно основание и совместимую с ним систему переходов."""
    if n == 14:
        h = _native.search(14, 4, 1, 0, (), (), 0, 0, 0, 42, b"", {"steps": 0})["chords"]
        p = (12, 13, 2, 4, 9, 5, 3, 10, 7, 6, 11, 8, 0, 1)
        s = (3, 2, 5, 4, 3, 5, 3, 2, 5, 2, 1, 2, 1, 2)
    elif n == 16:
        # Шаги ±1, ±3 и 8. Диаметр H равен двум, а за два шага в
        # цилиндре достижимы не более 50 из 96 вершин.
        h = [(i, (i + 3) % 16) for i in range(16)] + [(i, i + 8) for i in range(8)]
        p = (0, 13, 12, 9, 2, 7, 8, 3, 15, 5, 6, 14, 4, 11, 10, 1)
        s = (5, 4, 1, 5, 4, 5, 4, 3, 4, 3, 4, 1, 4, 3, 1, 3)
    else:
        raise ValueError("Нет готовой конструкции для этого порядка")
    e = tuple((n * a + i, n * ((a + s[i]) % 6) + p[i]) for a in range(6) for i in range(n))
    return tuple(h), e


def search(n, k, w, target, steps, seed, fixed=None):
    """Ищет подъём на заданном основании и перепроверяет результат независимым BFS."""
    verify.validate(n, k, w, 2)
    if w < 3 or n * w > 128 or target not in (2, 3):
        raise ValueError("Для циклического поиска нужны W≥3, NW≤128 и порог 2 или 3")
    if not 0 <= steps < 2**31 or not 0 <= seed < 2**64:
        raise ValueError("Неверное число шагов или начальное состояние")
    h = fixed
    if h is None:
        h = _native.search(n, k, 1, 0, (), (), 0, 0, 0, seed, b"", {"steps": 0})["chords"]
    cap = verify.check(n, k, 1, 0, h)["diameter"]
    lb, _ = rules.bound(n, k, w, 2, h=h, cap=cap)
    result = dict(n=n, k=k, w=w, l=2, seed=seed, budget=steps, target=target, chords=h, lower=lb)
    edges = _native.voltage(n, k, w, h, target, steps, seed)
    if not edges:
        return dict(result, status="UNKNOWN")
    d = verify.check(n, k, w, 2, h, edges)["diameter"]
    if not lb <= d <= target:
        raise ValueError("Нарушена оценка диаметра")
    return dict(result, status="FOUND", external=edges, diameter=d, exact_fixed=d == lb)
