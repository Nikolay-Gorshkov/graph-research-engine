"""Независимый контроль разрыва диаметров CR и Хаара из §5.1 docs/ring_gap.md.

Быстрая проверка одного результата и полный эксперимент из корня репозитория

    python3 -B research/ring_gap.py --separation 7 | python3 -B research/check_gap.py --record -
    python3 -B research/check_gap.py --full

Проверка готовой записи не импортирует ring_gap. В полном опыте обращаемся
только к его публичным результатам. Для малых порядков обходим графы в форме
Эрмита, для контрольных порогов перебираем определители, для больших чисел
проверяем арифметические условия теоремы и конкретные параметры свидетелей.
Последний опыт опирается на доказанную в §5.1 классификацию базисов.
"""

import argparse
import json
from collections import deque
from itertools import permutations
from math import gcd, isqrt


def _require(condition, message):
    """Проверяет условие и при запуске Python с оптимизацией."""
    if not condition:
        raise ValueError(message)


def _bfs(h, a, v):
    """Диаметр фактора по (h,0),(a,v) прямым обходом из одной вершины.

    Индекс в каждой доле равен hy+x. Переход через границу по y меняет
    координату x на противоположный сдвиг. Из любой вершины получаем
    тот же профиль по трансляциям и инверсии с обменом долей.
    """
    m = h * v
    distance = [-1] * (2 * m)
    distance[0] = 0
    queue = deque([0])
    while queue:
        z = queue.popleft()
        direction = 1 if z < m else -1
        y, x = divmod(z % m, h)
        carry, row = divmod(y + direction, v)
        offset = m if z < m else 0
        for to in (z % m, h * y + (x - direction) % h, h * row + (x - carry * a) % h):
            to += offset
            if distance[to] < 0:
                distance[to] = distance[z] + 1
                queue.append(to)
    _require(min(distance) == 0, "Несвязный фактор")
    return max(distance)


def _axis(p, q, a, b):
    """Есть ли среди трёх направлений шестиугольника генератор фактора."""
    return 1 in (gcd(q, b), gcd(p, a), gcd(p - q, b - a))


def _lower(m, d):
    """Проверяет дизъюнкцию трёх оценок §5.1 без округления порогов."""
    lo = isqrt(12 * m)
    hi = lo + int(lo * lo != 12 * m)
    e = d % 2
    x, y = 3 * d + e - lo, 6 * d + 3 * e - 2 * hi
    return (
        (x >= 0 and 3 * x * x >= 12 * m - lo * lo)
        or (y >= 0 and y * y >= hi * hi - 12 * m - 3 * e)
        or (5 * d + e) ** 2 >= 40 * m - 4 * e
    )


def small_minima(m):
    """Считает допустимые формы Эрмита и минимумы HTG, Haar и CR при N=2m.

    @param m Размер каждой доли, целое число от трёх.
    @return Число подрешёток и тройка минимумов.
    """
    _require(type(m) is int and m >= 3, "Нужно целое m≥3")
    count = 0
    htg = haar = cr = m + 1
    for h in range(2, m + 1):
        v, remainder = divmod(m, h)
        if remainder:
            continue
        # Единичный период возникает при h=1 либо v=1 и a=0,1.
        for a in range(2 if v == 1 else 0, h):
            d = _bfs(h, a, v)
            _require(_lower(m, d), f"Нарушена нижняя оценка при m={m}, h={h}, a={a}")
            htg = min(htg, d)
            if gcd(h, a, v) == 1:
                haar = min(haar, d)
            if _axis(h, 0, a, v):
                cr = min(cr, d)
            count += 1
    return count, (htg, haar, cr)


def _columns(p, q, a, d, exhaustive=False):
    """Находит максимум разности границ соседних рядов плиток при p≤d.

    В столбце x=jp+i сравниваем сечения плиток с центрами j(p,q)
    и (j+1)(p,q). Слагаемые в границах меняются аффинно между точками
    0, p-⌊d/2⌋, ⌈d/2⌉, q, p-q. Первые три задают доступность сечений,
    последние две — смену активных минимумов и максимумов. В разности
    один ряд сдвинут на a. Достаточно обеих сторон каждого разрыва
    и каждого излома. Режим exhaustive проверяет все p столбцов.
    """
    r, half = d // 2, (d + 1) // 2

    def bounds(x):
        j, i = divmod(x, p)
        low, high = d, -d
        if i < half:
            low, high = i, 0
        if p - i <= r:
            low, high = min(low, q), max(high, i + q - p)
        return low + j * q, high + j * q

    points = (0, p - r, half, q, p - q)
    xs = (
        range(p)
        if exhaustive
        else {(z + offset - side) % p for z in points for offset in (0, a) for side in (0, 1)}
    )
    return max(bounds(x - a)[0] - bounds(x)[1] for x in xs)


def _covers(d, basis):
    """Сравнивает реальный зазор между соседними рядами с допустимым."""
    p, q, a, b = basis
    return p <= d and b + _columns(p, q, a, d) <= d


def _enumerate(m, d, narrow):
    """Решает qa≡−m (mod p) для каждой пары p,q без классификации §5.1.

    В полном режиме используются только форма §2 и b≤d из §3.
    Для большого контрольного порядка включаем первые оценки §4
    на p,q и нижние оценки F до вычисления сечений. Отсечки по
    произведению, соседним квадратам и примитивности осей не нужны.
    """
    r, half = d // 2, (d + 1) // 2
    first = (m - half * half + r - 1) // r if narrow else (m + d - 1) // d
    for p in range(max(2, first), min(d, isqrt(4 * m // 3)) + 1):
        height = p - half
        slack = p * r + half * half - m
        lower = max(0, height - slack // height) if narrow and height > 0 else 0
        for q in range(lower, p // 2 + 1):
            common = gcd(p, q)
            if m % common:
                continue
            period = p // common
            start = (-m // common) * pow(q // common, -1, period) % period
            for a in range(start, p, period):
                b = (m + q * a) // p
                if b > d:
                    break
                if narrow and b + max(p - q - half, min(q, p - q - a)) > d:
                    continue
                basis = p, q, a, b
                if _covers(d, basis):
                    yield basis


def _threshold(j, w, r):
    """Проверяет три строгих неравенства, необходимые для применения таблицы §5.1."""
    m, d = j * (3 * j + 2 * w), 2 * j + w + r
    e = d % 2
    return (
        d * d + ((d + 1) // 2) ** 2 < 2 * m
        and 12 * j + 4 * w - 1 - 4 * w * w > 3 * (w + 3 * r + e + 1) ** 2
        and 4 * w * w + 12 * j + 4 * w + 1 > (2 * (w + 3 * r + e - 1) + e) ** 2 + 3 * e
    )


def _table(j, w, r):
    """Обе строки таблицы при x=0, без повторного включения u=0."""
    d = 2 * j + w
    for u in range(-r, r + 1):
        yield 2 * j, j, j + 2 * u, d + u
    for u in range(1, r + 1):
        yield 2 * j, j - 2 * u, j, d - u


def classify(j, w, r, *, narrow=False):
    """Проверяет классификацию на всех покрывающих базисах выбранного порога.

    @param j Параметр порядка m=j(3j+2w).
    @param w Параметр исходного порога D=2j+w.
    @param r Неотрицательная прибавка к D.
    @param narrow Использовать предварительные оценки §4 для больших порядков.
    @return Числа базисов всего, с циклическим фактором и с примитивной осью.
    """
    _require(w >= 2 and j >= w * w and r >= 0 and _threshold(j, w, r), "Вне области классификации §5.1")
    rows = set(_table(j, w, r))
    count = cyclic = primitive = 0
    for basis in _enumerate(j * (3 * j + 2 * w), 2 * j + w + r, narrow):
        p, q, a, b = basis
        delta, s, x = p - 2 * q, 2 * a - p, 2 * j - p
        _require(delta * s == x * (3 * x + 4 * w), "Не совпало произведение δs")
        _require(abs(delta - s) <= 2 * (2 * r - x), "Нарушена оценка |ν|")
        if not x:
            _require(basis in rows, "Пропущен базис при x=0")
        count += 1
        cyclic += gcd(p, q, a, b) == 1
        primitive += _axis(p, q, a, b)
    _require(count and (r or count == 1), "Нарушена единственность при исходном пороге")
    return count, cyclic, primitive


def _matches(m, basis, shifts):
    """Ищет одну из шести ориентаций, дающую ядро указанной решётки.

    Для меток i,k,l после вычитания i линейная форма имеет коэффициенты
    i−k и l−i. Проверяем сюръективность и оба периода. Равенство индекса
    m определителю гарантирует совпадение ядра с заданной решёткой.
    """
    p, q, a, b = basis
    for i, k, l in permutations(shifts):
        x, y = i - k, l - i
        if gcd(m, x, y) == 1 and (x * p + y * q) % m == (x * a + y * b) % m == 0:
            return True
    return False


def _exclude_square(product, limit, x):
    """Исключает Y²=product+ν² для всех |ν|≤limit без перебора знаков."""
    top = product + limit * limit
    if top < 0:
        return
    last = isqrt(top)
    if last * last < product:
        return
    # До R=200 достаточно прямой проверки каждого ν, поскольку limit≤3R.
    # На длинном интервале идём от каждого возможного квадрата обратно к ν².
    if limit <= 600:
        for nu in range(limit + 1):
            square = product + nu * nu
            _require(square < 0 or isqrt(square) ** 2 != square, f"Не исключён квадрат при x={x}")
    else:
        for root in range(last, -1 if product <= 0 else isqrt(product - 1), -1):
            diff = root * root - product
            _require(isqrt(diff) ** 2 != diff, f"Не исключён квадрат при x={x}")


def _residual_bases(j, w, c, extra):
    """Все покрывающие базисы нового семейства при пороге d=2j+w+extra.

    Из §5.1 исключаем g<h и g>h с фактическим 12m, где h=6j+2w.
    При x=2j−p остаются k=2extra−x и δs=3x²+4xw+4c. Для y=−x>extra
    правая часть плюс k² отрицательна по выпуклости и обоим концам
    допустимого интервала. При −extra≤x≤2extra, x≠0, проверяем квадраты.
    Для x=0 пишем δ=2a, s=2b. Тогда ab=c, a,b>0 и из целочисленности
    второй координаты следует V=(b−a)/2 целое. При |V|≤extra число
    T=(a+b)/2 однозначно задано уравнением T²=c+V². Проверяем оба
    порядка множителей, не предполагая, какие из них даст генератор.
    """
    m, h, d = j * (3 * j + 2 * w) + c, 6 * j + 2 * w, 2 * j + w + extra
    e = d % 2
    _require(
        (h - 1) ** 2 < 12 * m <= h * h
        and d * d + ((d + 1) // 2) ** 2 < 2 * m
        and 12 * m - (h - 1) ** 2 > 3 * (3 * d + e - h + 1) ** 2
        and (h + 1) ** 2 - 12 * m > (6 * d + 3 * e - 2 * h - 2) ** 2 + 3 * e,
        "Нарушены условия исключения g≠h",
    )
    last = isqrt(4 * m // 3) - 2 * j
    if last > extra:
        for y in (extra + 1, last):
            _require(y * y - (w - extra) * y + extra**2 + c < 0, "Не исключены x < −R")
    for x in range(-extra, 2 * extra + 1):
        if not x:
            continue
        _exclude_square(x * (3 * x + 4 * w) + 4 * c, 2 * extra - x, x)
    for v in range(-extra, extra + 1):
        t = isqrt(c + v * v)
        if t * t != c + v * v:
            continue
        p, q, a, b = 2 * j, j - t + v, j + t + v, 2 * j + w + v
        _require(p * b - q * a == m and 3 * p * p <= 4 * m, "Неверный определитель или длина периода")
        _require(p >= 2 and 0 <= 2 * q <= p and 0 <= a < p, "Неверная форма базиса")
        if _covers(d, (p, q, a, b)):
            yield p, q, a, b


def _residual_record(r, data):
    """Исключает меньшие диаметры и проверяет ядра предъявленных графов."""
    j, w = data["j"], data["w"]
    c, z = data.get("residual"), data.get("center")
    # В первой серии z=0 или 1. В равномерной серии z=q−2s при r=q+s.
    # Аргумент по всем |V|≤z+r не требует знания конкретного выбора q,s.
    _require(type(c) is int and c > 0 and type(z) is int and 0 <= z < r, "Неверные остаток или центр")
    # Вместо асимптотической достаточной оценки w используем точные
    # неравенства _residual_bases. Это сохраняет и малые сертификаты.
    _require(w > 0 and j >= w * w, "Неверные j,w")
    m, d = j * (3 * j + 2 * w) + c, 2 * j + w + z
    _require(data["n"] == 2 * m and data["gap"] == r, "Не совпадает порядок или разрыв")
    _require((data["htg"], data["haar"], data["cr"]) == (d, d, d + r), "Неверные минимумы")
    haar, cr = [], []
    for basis in _residual_bases(j, w, c, z + r):
        _require(not _covers(d - 1, basis), "Есть меньший диаметр HTG")
        if _covers(d, basis) and gcd(*basis) == 1:
            haar.append(basis)
        if _axis(*basis):
            _require(not _covers(d + r - 1, basis), "Есть меньший диаметр CR")
            cr.append(basis)
    _check_witnesses(m, data, haar, cr)
    return data["n"].bit_length()


def _check_witnesses(m, data, haar, cr):
    """Проверяет соответствие параметров одному из подтверждённых базисов."""
    step, shifts = data["step"], data.get("shifts")
    _require(
        3 <= step <= m and step % 2 and any(_matches(m, basis, (0, -1, step // 2)) for basis in cr),
        "Неверный шаг CR",
    )
    _require(isinstance(shifts, (tuple, list)) and len(shifts) == 3, "Нужны три сдвига")
    _require(
        all(type(x) is int and 0 <= x < m for x in shifts) and len(set(shifts)) == 3, "Неверные сдвиги"
    )
    _require(any(_matches(m, basis, shifts) for basis in haar), "Неверное ядро Хаара")


def check_record(r, data):
    """Проверяет разрыв и оба параметрических свидетеля без вызовов ring_gap.

    @param r Заявленная положительная разница диаметров.
    @param data Результат exact_separation с целыми полями.
    @return Длина двоичной записи N. Несоответствие вызывает ValueError.
    """
    _require(type(r) is int and r > 0 and isinstance(data, dict), "Некорректный разрыв или запись")
    keys = ("n", "j", "w", "htg", "haar", "cr", "gap", "step")
    _require(all(type(data.get(key)) is int for key in keys), "Нужны целые параметры")
    if "residual" in data or "center" in data:
        return _residual_record(r, data)
    j, w = data["j"], data["w"]
    m, d = j * (3 * j + 2 * w), 2 * j + w
    _require(w >= 12 * (r + 1) ** 2 and j >= w * w and not (j % 2 or w % 2), "Неверные j,w")
    _require(data["n"] == 2 * m and data["gap"] == r, "Не совпадает порядок или разрыв")
    _require((data["htg"], data["haar"], data["cr"]) == (d, d + 1, d + r + 1), "Неверные минимумы")
    _require(_threshold(j, w, r) and _threshold(j, w, 0), "Нарушены условия исключения g≠h")

    # При x<0 и y=-x≥1 имеем (z+k²)/4 ≤ y(-w/3+r+r²)<0.
    _require(w > 3 * (r + r * r), "Не исключены отрицательные x")
    for basis in _table(j, w, r):
        _require(not _axis(*basis), "Есть примитивная ось при x=0")
    for x in range(1, 2 * r + 1):
        _exclude_square(x * (3 * x + 4 * w), 2 * r - x, x)

    haar = 2 * j, j, j + 2, d + 1
    if r % 2:
        radicand = w + r * r + r + 1
        root = isqrt(radicand)
        _require(root * root == radicand, "Нет целого корня L")
        cr = 2 * j - 1, j - root + r, j + root + r, d + r + 1
    else:
        cr = 2 * j, j, j + 2 * (r + 1), d + r + 1
    for basis, target in (((2 * j, j, j, d), d), (haar, d + 1), (cr, d + r + 1)):
        p, q, a, b = basis
        _require(p * b - q * a == m and 3 * p * p <= 4 * m, "Неверный определитель или длина периода")
        _require(p >= 2 and 0 <= 2 * q <= p and 0 <= a < p, "Неверная форма базиса")
        _require(_covers(target, basis) and not _covers(target - 1, basis), "Не совпал диаметр по сечениям")
    _check_witnesses(m, data, (haar,), (cr,))
    return data["n"].bit_length()


def _read(stream):
    """Декодирует обычный и шестнадцатеричный вывод ring_gap --separation."""
    data = json.load(stream)
    _require(isinstance(data, dict), "Ожидается объект JSON")
    if isinstance(data.get("n"), str):
        for key in data:
            if key == "shifts":
                data[key] = [int(x, 16) for x in data[key]]
            else:
                data[key] = int(data[key], 16)
    return data


def _full(subject):
    """Сравнивает независимые проверки с публичными результатами модуля."""
    forms = 0
    for m in range(3, 181):
        count, minima = small_minima(m)
        expected = subject.htg_minima(2 * m)[0], subject.haar_minima(2 * m)[0], subject.all_minima(2 * m)[0]
        _require(minima == expected, f"Не совпали минимумы при m={m}")
        forms += count
    thresholds = bases = 0
    for w in range(2, 9):
        for j in range(w * w, w * w + 10):
            for r in range(3):
                if _threshold(j, w, r):
                    thresholds += 1
                    bases += classify(j, w, r)[0]
    for w in (5, 9, 13, 17):
        _, cyclic, primitive = classify(2 * w * w, w, 1, narrow=True)
        _require(cyclic == primitive == 0, "Нарушена оценка для j=2w²")
    control = [classify(125202, 342, r, narrow=True) for r in range(6)]
    for r, (_, cyclic, primitive) in enumerate(control):
        _require(bool(cyclic) == (r >= 1) and bool(primitive) == (r == 5), "Не подтверждён разрыв 4")
    gaps = [*range(1, 51), 64, 99, 100, 127, 128, 199, 200]
    sizes = [check_record(r, subject.exact_separation(r)) for r in gaps]
    return dict(
        max_index=180,
        forms=forms,
        thresholds=thresholds,
        covering_bases=bases,
        control=control,
        gaps=gaps,
        min_bits=min(sizes),
        max_bits=max(sizes),
    )


def main():
    """Проверяет одну запись либо выполняет все контрольные опыты."""
    parser = argparse.ArgumentParser(
        description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter
    )
    group = parser.add_mutually_exclusive_group(required=True)
    group.add_argument("--full", action="store_true", help="все опыты, включая разрывы 199 и 200")
    group.add_argument("--gap", type=int, help="построить и проверить запись для положительного разрыва")
    group.add_argument(
        "--record", type=argparse.FileType("r", encoding="utf-8"), help="JSON из файла или - для stdin"
    )
    args = parser.parse_args()
    if args.record is not None:
        data = _read(args.record)
        gap = data.get("gap")
        result = dict(gap=gap, bits=check_record(gap, data))
    else:
        if __package__:
            from . import ring_gap
        else:
            import ring_gap
        if args.full:
            result = _full(ring_gap)
        else:
            gap = args.gap
            result = dict(gap=gap, bits=check_record(gap, ring_gap.exact_separation(gap)))
    print(json.dumps(result))


if __name__ == "__main__":
    try:
        main()
    except (TypeError, ValueError, ArithmeticError) as error:
        raise SystemExit(f"Ошибка проверки. {error}") from None
