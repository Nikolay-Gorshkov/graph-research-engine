"""Проверка сертификатов для шести копий K_{9,9} с внешней степенью пять.

Запуск: python -m research.check_nine_lp. Верификатору достаточно стандартной
библиотеки Python. Он проверяет неравенства в целых числах без округления.

Условие: для любых долей X,Y разных слоёв число рёбер h(X,Y) не меньше
четырёх. Проверяется случай, когда не все суммы M_ij между слоями равны
18. Равномерный случай разобран отдельно в research/check_nine.py.
Меньшие h(X,Y) этими доказательствами не исключены.

1. Таблицы и профили
---------------------
Положим q_ij=M_ij−16. В строке слоя сумма q равна 18·5−5·16=10.
Неравномерная таблица имеет минимальный элемент вне диагонали 0 или 1.
В _tables помещаем его в позицию 01. При заполнении строки i столбцы
j>i с одинаковыми предыдущими записями можно отсортировать перестановкой
будущих слоёв. Канонический представитель получаем по всем возможным
первым слоям с сортировкой остальных по первой строке и всеми порядками
при равенстве. Это минимум по всем перестановкам для построчной записи
верхнего треугольника. Всего 2273 класса, в том числе 2220 с минимумом 0.

У вершины x в доле X слоя i профиль содержит числа t_j(x) соседей в
остальных слоях и номер u слоя с повтором одной доли, либо −1. По §1
research/check_nine.py каждое t_j≤2, а повтор возможен только один,
в этом случае остальные три внешних ребра ведут в три разных слоя.
Более того, для S из долей, затронутых x, и d=5−|S| имеем

   25 ≥ 9d + ∑_{Y' в S} h(X',Y) = 20 + 5d + ∑_{Y' в S} (h(X',Y)−4).

Таким образом, при повторе d=1 все 25 маршрутов нужны и h(X',Y)=4
для каждой затронутой Y'. Положим g(X,Y)=h(X,Y)−4.

2. Необходимые маршруты
------------------------
Для данного x в слое i и другого слоя j назовём долю Y слоя j целевой,
если x не касается противоположной доли Y'. Число целевых долей равно
c_j(x)=2−t_j(x)+[j=u]. В каждой такой Y обязательны все вершины y без
соседа в X'. Они достижимы только внешними путями. Таких вершин не меньше
5−g(X',Y). Значит из x в j обязательны ≥5c_j(x)−q_ij целей. Для всех
x из i суммарно требуются как минимум

    ∑_x 5c_j(x) − 5q_ij.

Действительно, положительная поправка g(X',Y) берётся не более пяти раз:
если она положительна, ни одна вершина в X не может иметь повтор в Y',
а в Y' ведут как минимум четыре ребра из X.

Для первого шага x→z в слой k функция _capacity считает верхние пределы
f_j(x,z) числа обязательных целей в j через эту ветвь. Если c_j(x)=0,
он равен нулю. При k=j учитываем саму z, только если и c_i(z)>0.
При k≠j можно использовать не более t_j(z) рёбер и не более одного на
целевую долю, кроме возможного повтора у z в j. Сумма пределов не выше
пяти (прямое ребро и четыре продолжения без возврата).

Потеря 5−∑_j f_j(x,z) неотрицательна. Суммарная потеря по пяти соседям
не превосходит пяти, при повторе у x она равна нулю. Без повтора каждая
двойка в t(x) делает бесполезными два прямых перехода. Проверяя ребро
xz, добавляем эти неизбежные потери других ветвей, исключая уже учтённое
прямое ребро. Иных ограничений на пары профилей не накладываем.

Сумма потерь по всем вершинам слоя i не превосходит 50, даже если добавить
по 5 за каждый повтор у вершины из i. В самом деле, из первой формулы
запас вершины сверх требуемого числа целей не больше
5−5d−∑_{Y' в S}g(X',Y). Любое положительное слагаемое g учтено минимум
четыре раза (по h(X,Y')≥4 без повторов в Y'), а их сумма по двум долям
слоя i равна 10. Итого 18·5−4·10=50.

3. Необходимая линейная система
--------------------------------
Неотрицательные неизвестные — количества вершин каждого профиля, рёбер
между профилями и обязательных пар, покрытых через третий слой. Для
последних выбираем по кратчайшему пути каждой обязательной паре.
Обязательность симметрична, поэтому пути через k для i,j считаются
одной переменной, ограниченной сверху суммой f по первым рёбрам в каждом
из двух направлений. Прямые пути ограничены отдельно. Числа вершин
и числа межслойных рёбер имеют точные предписанные суммы, каждый профиль
даёт ровно t_j рёбер в j на вершину. Добавляем неравенства §2. В общей
системе не используем ограничение 5c_j−q_ij для отдельного профиля,
так как его правая часть умножалась бы на неизвестное число вершин.
При фиксированной таблице добавляем его для каждого профиля.

4. Проверка
-----------
Коэффициенты в файле получены решением вспомогательной задачи линейного
программирования. Окончательный вывод не зависит от точности решателя.
Строки записаны в виде A v ≤ b, первые eq строк — равенства. Множители
w целые и неотрицательные на неравенствах. Поскольку 0≤v≤60 (18 вершин,
не более 26 рёбер на пару слоёв, через слой k не более 18·2·2 путей,
точнее не более 2M_ik≤52), необходимое условие имеет вид

    w·b ≥ 60 ∑_s min(0,(w A)_s).

Проверяется строгое нарушение. Для общей системы правая часть b аффинна
по q, поэтому одни множители могут исключить много таблиц. Для частных
систем проверяем каждую таблицу отдельно. Вся арифметика — целые Python.

Для независимого повторения поиска на одной из таблиц, например,
uv run --no-project --with scipy python -m research.check_nine_lp --solve 122232232312212
Цифры в шестнадцатеричной записи задают q в порядке 01, 02, ..., 45.
Решатель ищет w, минимизируя w·b при w A ≥ 0 и |w_i| ≤ 1 с условиями
на знаки из предыдущего абзаца. Умножаем найденный вектор на степень
десяти и округляем, затем проверяем строгий целочисленный критерий.
Команда не изменяет файл сертификатов. Без --solve SciPy не нужен.
"""

import argparse
import gzip
import json
from itertools import combinations, permutations, product
from pathlib import Path

LAYERS = tuple(range(6))
PAIRS = tuple(combinations(LAYERS, 2))
DATA = Path(__file__).with_suffix(".json.gz")


def _canonical(table):
    starts = [tuple(sorted(row[:i] + row[i + 1 :])) for i, row in enumerate(table)]
    first = min(starts)
    best = None
    for i, prefix in enumerate(starts):
        if prefix != first:
            continue
        groups = [
            permutations(j for j in LAYERS if j != i and table[i][j] == v) for v in sorted(set(first))
        ]
        for pieces in product(*groups):
            p = sum(pieces, ())
            suffix = tuple(table[p[a]][p[b]] for a, b in combinations(range(5), 2))
            if best is None or suffix < best:
                best = suffix
    return first + best


def _tables():
    table = [[0] * 6 for _ in LAYERS]
    rest = [10] * 6
    found = set()

    def visit(step):
        if step == len(PAIRS):
            if not rest[5]:
                found.add(_canonical(table))
            return
        i, j = PAIRS[step]
        low = table[0][1] if step else 0
        high = min(rest[i], rest[j]) if step else 1
        if j > i + 1 and all(table[a][j - 1] == table[a][j] for a in range(i)):
            low = max(low, table[i][j - 1])
        if j == 5:
            low = max(low, rest[i])
        for a in range(low, high + 1):
            table[i][j] = table[j][i] = a
            rest[i] -= a
            rest[j] -= a
            visit(step + 1)
            rest[i] += a
            rest[j] += a

    visit(0)
    return sorted(found)


def _profiles(i):
    for rest in product(range(3), repeat=5):
        if sum(rest) == 5:
            t = rest[:i] + (0,) + rest[i:]
            yield t, -1
            if t.count(2) == 1:
                yield t, t.index(2)


def _capacity(i, k, source, neighbor):
    a, u = source
    b, v = neighbor
    f = [0] * 6
    for j in LAYERS:
        if j == i:
            continue
        c = 2 - a[j] + (u == j)
        if c:
            f[j] = int(b[i] - (v == i) < 2) if j == k else min(b[j], c + (v == j))
    return f


def _allowed(profile, other_layer, loss):
    t, u = profile
    if u >= 0:
        return loss == 0
    return loss + 2 * t.count(2) - (t[other_layer] - 1) <= 5


class _System:
    """Столбцы A и правая часть в виде base + factor·q_ij.

    Для частной системы также запоминаем, где в столбце числа вершин
    нужно вычесть q_ij из коэффициента неравенства профиля.
    """

    def __init__(self, fixed):
        profiles = {i: list(_profiles(i)) for i in LAYERS}
        pair_index = {pair: index for index, pair in enumerate(PAIRS)}
        self.rhs = []
        self.columns = []
        self.adjust = []

        def row(base=0, pair=None, factor=0):
            index = pair_index[tuple(sorted(pair))] if pair else None
            self.rhs.append((base, index, factor))
            return len(self.rhs) - 1

        # Сначала равенства, множители на них свободны по знаку.
        mass, edges, degree = {}, {}, {}
        for i in LAYERS:
            mass[i] = row(18)
            for j in LAYERS:
                if i != j:
                    edges[i, j] = row(16, (i, j), 1)
            for s, (a, _) in enumerate(profiles[i]):
                for j in LAYERS:
                    if a[j]:
                        degree[i, s, j] = row()
        self.eq = len(self.rhs)
        # Неравенства для потерь, суммарных целей и маршрутов через k.
        total, required, via, individual, energy = {}, {}, {}, {}, {}
        for i in LAYERS:
            total[i] = row(50)
            for j in LAYERS:
                if i == j:
                    continue
                required[i, j] = row(0, (i, j), 5)
                for k in LAYERS:
                    if k != i and k != j:
                        via[i, j, k] = row()
                if fixed:
                    for s, (a, u) in enumerate(profiles[i]):
                        if a[j] < 2 or u == j:
                            individual[i, s, j] = row()
            for s in range(len(profiles[i])):
                energy[i, s] = row()

        # Столбец числа вершин каждого профиля.
        for i in LAYERS:
            for s, (a, u) in enumerate(profiles[i]):
                col = [(mass[i], 1), (energy[i, s], -5 if u < 0 else 0)]
                if u >= 0:
                    col.append((total[i], 5))
                for j in LAYERS:
                    if i == j:
                        continue
                    if a[j]:
                        col.extend(((edges[i, j], a[j]), (degree[i, s, j], -a[j])))
                    quota = 5 * (2 - a[j] + (u == j))
                    if quota:
                        col.append((required[i, j], quota))
                        if fixed:
                            r = individual[i, s, j]
                            col.append((r, quota))
                            self.adjust.append((len(self.columns), r, pair_index[min(i, j), max(i, j)]))
                self.columns.append(col)

        # Одна переменная на оба направления через третий слой.
        for i, j in PAIRS:
            for k in LAYERS:
                if k != i and k != j:
                    self.columns.append(
                        [(via[i, j, k], 1), (via[j, i, k], 1), (required[i, j], -1), (required[j, i], -1)]
                    )

        # Столбцы чисел рёбер между профилями.
        for i, k in PAIRS:
            for s, source in enumerate(profiles[i]):
                if not source[0][k]:
                    continue
                for t, neighbor in enumerate(profiles[k]):
                    if not neighbor[0][i]:
                        continue
                    f = _capacity(i, k, source, neighbor)
                    h = _capacity(k, i, neighbor, source)
                    if not _allowed(source, k, 5 - sum(f)) or not _allowed(neighbor, i, 5 - sum(h)):
                        continue
                    col = []
                    for x, y, p, cap in ((i, k, s, f), (k, i, t, h)):
                        col.append((degree[x, p, y], 1))
                        loss = 5 - sum(cap)
                        if loss:
                            col.extend(((energy[x, p], loss), (total[x], loss)))
                        for j, num in enumerate(cap):
                            if num:
                                col.append((required[x, y] if j == y else via[x, j, y], -num))
                                if fixed:
                                    col.append((individual[x, p, j], -num))
                    self.columns.append(col)

    def cut(self, weights, case=None):
        """Возвращает точное необходимое неравенство c·q + b ≥ 0."""
        if len(weights) != len(self.rhs) or any(type(w) is not int for w in weights):
            raise ValueError("Неверная длина или тип множителей")
        if any(w < 0 for w in weights[self.eq :]):
            raise ValueError("Отрицательный множитель неравенства")
        if bool(self.adjust) != (case is not None):
            raise ValueError("Множители относятся к другой системе")
        coeff = [0] * 16
        for w, (base, index, factor) in zip(weights, self.rhs, strict=True):
            coeff[-1] += w * base
            if index is not None:
                coeff[index] += w * factor
        products = [sum(weights[r] * value for r, value in col) for col in self.columns]
        for col, r, index in self.adjust:
            products[col] -= weights[r] * case[index]
        coeff[-1] -= 60 * sum(min(0, value) for value in products)
        return tuple(coeff)


def _orders():
    """Перестановки 15 позиций, индуцированные перенумерацией слоёв."""
    index = {pair: i for i, pair in enumerate(PAIRS)}
    return [tuple(index[min(p[i], p[j]), max(p[i], p[j])] for i, j in PAIRS) for p in permutations(LAYERS)]


def _excludes(cut, case):
    return sum(a * b for a, b in zip(cut[:-1], case, strict=True)) + cut[-1] < 0


def check(path=DATA):
    """Проверяет все таблицы независимо от записанного в файле их числа."""
    with gzip.open(path, "rt", encoding="ascii") as f:
        data = json.load(f)
    common = _System(False)
    partial = _System(True)
    rows = _tables()
    orders = _orders()
    cuts = [common.cut(w) for w in data["common"]]
    if len(rows) != 2273 or sum(row[0] == 0 for row in rows) != 2220:
        raise ValueError("Неполный перебор сумм между слоями")
    total = 0
    for case, code in zip(rows, data["cover"], strict=True):
        if type(code) is not int or code < 0:
            raise ValueError("Неверный номер сертификата")
        if code:
            index, order = divmod(code - 1, len(orders))
            tested = tuple(case[i] for i in orders[order])
            cut = cuts[index]
            total += 1
        else:
            tested = case
            key = "".join(format(x, "x") for x in case)
            cut = partial.cut(data["individual"][key], case)
        if not _excludes(cut, tested):
            raise ValueError(f"Сертификат не исключил таблицу {case}")
    return len(cuts), total, len(rows) - total


def _solve(case, fixed):
    """Поиск новых множителей. Для принятия результата используется только cut."""
    import numpy as np
    from scipy.optimize import linprog
    from scipy.sparse import coo_matrix

    system = _System(fixed)
    changes = {(col, row): case[index] for col, row, index in system.adjust}
    entries = [
        (col, row, changes.get((col, row), 0) - value)
        for col, terms in enumerate(system.columns)
        for row, value in terms
    ]
    cols, rows, values = zip(*entries, strict=True)
    shape = len(system.columns), len(system.rhs)
    dual = coo_matrix((values, (cols, rows)), shape=shape).tocsr()
    costs = [base if index is None else base + factor * case[index] for base, index, factor in system.rhs]
    limits = [(-1, 1) if r < system.eq else (0, 1) for r in range(len(costs))]
    result = linprog(costs, dual, np.zeros(shape[0]), bounds=limits, method="highs-ipm")
    if result.success:
        for power in range(3, 10):
            weights = [round(float(value) * 10**power) for value in result.x]
            cut = system.cut(weights, case if fixed else None)
            if _excludes(cut, case):
                return weights
    return None


def main():
    parser = argparse.ArgumentParser(description="Проверка сертификатов для K_{9,9} на шести слоях")
    parser.add_argument("--solve", help="получить новые множители для таблицы из 15 цифр в основании 16")
    args = parser.parse_args()
    if args.solve is None:
        n, common, individual = check()
        print(f"Общих сертификатов {n}, исключено таблиц {common}, частных исключений {individual}")
        return
    try:
        case = tuple(int(c, 16) for c in args.solve)
    except ValueError:
        parser.error("Ожидаются шестнадцатеричные цифры")
    if case not in _tables():
        parser.error("Требуется каноническая неравномерная таблица")
    for fixed in (False, True):
        weights = _solve(case, fixed)
        if weights is not None:
            print(json.dumps({"fixed": fixed, "table": args.solve, "weights": weights}))
            return
    raise SystemExit("Новых проверенных множителей не найдено")


if __name__ == "__main__":
    main()
