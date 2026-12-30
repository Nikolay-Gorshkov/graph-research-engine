"""Вклад поиска шаблонов между двумя циркулянтами после прямых оценок.

Запуск из корня репозитория
    .venv/bin/python -m research.check_v13_pairs > scratch/pairs_v13.json

Перебираются параметры, а не значения из контрольных таблиц. Явно отделены
ответы при нулевом бюджете GRE от результатов поиска в узком классе.
"""

import json

from engine.free_minimum import minimize
from engine.free_model import Spec
from engine.prism_involutions import candidate
from research.check_v13_random import inspect


def main():
    unresolved = 0
    solved = []
    for n in range(4, 49):
        for k in range(3, n):
            if n * k % 2:
                continue
            for l in range(1, n + 1):
                p = Spec(n, k, 2, l)
                result = minimize(p, seconds=0)
                if result["proved"] or result["lb"] != 2:
                    continue
                unresolved += 1
                if (edges := candidate(p)) is None:
                    continue
                # N>1 и неполнота обеспечивают независимую нижнюю границу 2.
                if k + l == 2 * n - 1 or inspect((n, k, 2, l, 1, 0), edges) != 2:
                    raise ValueError(f"{p}: не подтверждён минимум два")
                solved.append((n, k, 2, l))
    print(json.dumps(dict(unresolved_lb2=unresolved, certified=len(solved), params=solved), indent=2))


if __name__ == "__main__":
    main()
