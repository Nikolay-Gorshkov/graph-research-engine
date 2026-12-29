"""Полная проверка фиксированных оснований для W=2, L=1 и N=4…9.

После сборки GRE запустить .venv/bin/python -B research/check_prism.py.
Независимый перебор проверяет расстояния на 2N вершинах для всех биекций
в лексикографическом порядке до первого успеха. Для отрицательного ответа
требуется N! проверок. Временная программа C++20 не включает код GRE.
"""

import json
import os
import subprocess
import sys
import tempfile
from itertools import combinations
from math import factorial
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from engine import _native, prism, verify

BRUTE = r"""
#include <algorithm>
#include <bit>
#include <iostream>
#include <numeric>

bool within_two(int n, const unsigned* h, const int* p) {
    unsigned adj[18];
    for (int i = 0; i < n; ++i) {
        adj[i] = h[i] | (1u << (n + p[i]));
        adj[n + p[i]] = (h[p[i]] << n) | (1u << i);
    }
    for (int i = 0; i < 2*n; ++i) {
        unsigned seen = adj[i] | (1u << i);
        for (unsigned q = adj[i]; q; q &= q - 1)
            seen |= adj[std::countr_zero(q)];
        if (seen != (1u << (2*n)) - 1)
            return false;
    }
    return true;
}

int main() {
    int n, p[9];
    unsigned h[9];
    while (std::cin >> n) {
        if (n < 4 || n > 9)
            return 1;
        for (int i = 0; i < n; ++i)
            if (!(std::cin >> h[i]) || h[i] >= (1u << n))
                return 1;
        std::iota(p, p + n, 0);
        int count = 0;
        bool found;
        do {
            ++count;
            found = within_two(n, h, p);
        } while (!found && std::next_permutation(p, p + n));
        std::cout << found << ' ' << count << '\n';
    }
}
"""


def bases(n, k):
    """Каждая хорда выбирается один раз, при обработке её меньшего конца."""
    need = [k - 2] * n
    chords = []

    def visit(i):
        if i == n:
            yield tuple(chords)
            return
        available = [j for j in range(i + 2, n - (i == 0)) if need[j]]
        for take in combinations(available, need[i]):
            for j in take:
                chords.append((i, j))
                need[j] -= 1
            yield from visit(i + 1)
            for j in take:
                chords.pop()
                need[j] += 1

    yield from visit(0)


def brute(cases):
    """Сравнение с полным графом без использования критерия упаковки."""
    lines = []
    for n, k, h in cases:
        adj = verify.rebuild(n, k, 1, 0, h)
        rows = [sum(1 << j for j in row) for row in adj]
        lines.append(" ".join(map(str, (n, *rows))))
    with tempfile.TemporaryDirectory() as work:
        source = Path(work) / "check.cpp"
        binary = Path(work) / "check"
        source.write_text(BRUTE)
        compiler = os.environ.get("CXX", "c++")
        subprocess.run([compiler, "-std=c++20", "-O3", source, "-o", binary], check=True)
        raw = subprocess.check_output([binary], text=True, input="\n".join(lines))
    return [tuple(map(int, row.split())) for row in raw.splitlines()]


def check(n, k, h, expected):
    """Сопоставляет fixed, прямой обмен и точный DFS с независимым ответом."""
    adj = verify.rebuild(n, k, 1, 0, h)
    p = prism.fixed(adj)
    if p is None or bool(p) != expected:
        raise ValueError(("fixed", n, k, h, p, expected))
    holes = [sum(1 << j for j in range(n) if j != i and j not in row) for i, row in enumerate(adj)]
    switched = prism._switch(holes)
    if switched is None and n > 2 * (n - 1 - k) ** 2:
        raise ValueError(("Sauer–Spencer", n, k, h))
    for perm in (p, switched):
        if perm:
            e = [(i, n + j) for i, j in enumerate(perm)]
            if not expected or verify.check(n, k, 2, 1, h, e)["diameter"] != 2:
                raise ValueError(("биекция", n, k, h, perm))
    state = b""
    while True:
        batch = _native.exact(n, k, 2, 1, h, 2, 500, 1, state)
        if batch["solutions"] or batch["done"]:
            break
        state = batch["state"]
    if bool(batch["solutions"]) != expected:
        raise ValueError(("exact", n, k, h, expected))


def main():
    cases = [(n, k, h) for n in range(4, 10) for k in range(3, n) if n * k % 2 == 0 for h in bases(n, k)]
    found = attempts = 0
    for (n, k, h), (yes, count) in zip(cases, brute(cases), strict=True):
        if not yes and count != factorial(n):
            raise ValueError("Неполный перебор отрицательного ответа")
        check(n, k, h, yes)
        found += yes
        attempts += count
    totals = (len(cases), found, len(cases) - found, attempts)
    if totals != (5234, 3408, 1826, 710606472):
        raise ValueError(("Контрольные числа изменились", totals))
    print(json.dumps(dict(zip(("cases", "yes", "no", "permutations"), totals, strict=True))))


if __name__ == "__main__":
    main()
