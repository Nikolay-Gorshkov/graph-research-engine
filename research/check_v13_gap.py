"""Независимая конечная проверка леммы о покрытии из приложения А НИР v13.

Из корня GRE запустите
    python3 research/check_v13_gap.py > scratch/validation_gap.json

Вместо перебора минимальных диаметров по формам Эрмита здесь проверяется
каждый базис (p,q), (alpha,beta) в указанной области, включая неприведённые.
Базисы могут описывать изоморфные графы. Конечная проверка не заменяет
доказательства леммы и не проверяет асимптотическое утверждение о разрыве.
"""

import argparse
import json
from collections import deque


def diameter(p: int, q: int, alpha: int, beta: int) -> int:
    """Обход в ширину в двух копиях группы классов без сведения базиса.

    Координаты класса (x,y) — числители его разложения по базису по
    модулю m. Ядро этого отображения совпадает с решёткой. Переходы
    соответствуют трём сдвигам (0,0), (-1,0) и (0,1). Сдвиги в обеих долях
    и инверсия с обменом долей позволяют начинать обход в любой вершине.
    """
    m = p * beta - q * alpha
    steps = ((0, 0), (-beta, q), (-alpha, p))
    source = (1, 0, 0)
    distance = {source: 0}
    queue = deque([source])
    while queue:
        side, x, y = queue.popleft()
        for u, v in steps:
            target = (-side, (x + side * u) % m, (y + side * v) % m)
            if target not in distance:
                distance[target] = distance[side, x, y] + 1
                queue.append(target)
    if len(distance) != 2 * m:
        raise ValueError(f"Не все классы достижимы, базис {(p, q, alpha, beta)}")
    return max(distance.values())


def verify(max_p: int, max_m: int) -> dict[str, int]:
    """Проверить необходимость, достаточность в её области и две оценки следом."""
    bases = thresholds = sufficient_domain = reached = 0
    for p in range(2, max_p + 1):
        for q in range(1 + p // 2):
            c = p - q
            for alpha in range(p):
                for beta in range(1, (max_m + q * alpha) // p + 1):
                    m = p * beta - q * alpha
                    if 4 * m < 3 * p * p:
                        continue
                    basis = (p, q, alpha, beta)
                    actual = diameter(*basis)
                    bases += 1
                    d = p
                    while d * d + ((d + 1) // 2) ** 2 < 2 * m:
                        half = (d + 1) // 2
                        thresholds += 1
                        sufficient_domain += c <= half
                        condition = beta + max(0, c - half, c - alpha) <= d
                        if c <= half and condition and actual > d:
                            raise ValueError(f"Недостаточность при {basis}, d={d}, D={actual}")
                        if actual <= d:
                            reached += 1
                            t = min(c, half)
                            first = p * d - m >= c * (p - t) + q * abs(alpha - t)
                            second = p * (d // 2) + half * half >= m
                            if not (condition and first and second):
                                raise ValueError(f"Нарушена оценка при {basis}, d={d}, D={actual}")
                        d += 1
    return {
        "max_p": max_p,
        "max_m": max_m,
        "bases": bases,
        "thresholds": thresholds,
        "thresholds_in_sufficiency_domain": sufficient_domain,
        "thresholds_reached": reached,
        "discrepancies": 0,
    }


def main() -> None:
    """Вывести результаты проверки в JSON."""
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--max-p", type=int, default=18)
    parser.add_argument("--max-m", type=int, default=270)
    args = parser.parse_args()
    if args.max_p < 2 or args.max_m < 3:
        parser.error("требуются max-p ≥ 2 и max-m ≥ 3")
    print(json.dumps(verify(args.max_p, args.max_m), indent=2))


if __name__ == "__main__":
    main()
