"""Квадратные группы при m=3, r=2^e≥8. Достигаются диаметры 2 и 4.

В каждой из трёх групп берём F_r². Внутри группы i смежность задаётся
равенством y+y'=xx'+c_i. При разных x один общий сосед получается
вычитанием двух уравнений. Если он совпал с концом пути, уже есть ребро.
В столбце x²=c_i петли заменяем паросочетанием между разными y.

Между группами i,j оставляем x неизменным и разрешаем y+y' из множества
S_ij. Оно и его сдвиг на c_i+c_j разбивают поле. Поэтому любой паре целей
в разных группах подходят два шага в одном из порядков, сначала смена
группы или сначала внутреннее ребро. Возможная петля вновь избыточна.
Внутри одного столбца своей группы все разности покрываются через одну
из двух других групп, поскольку S_ij+S_ij не хватает только c_i+c_j.
Таким образом, степень равна r+2(r/2)=2r, диаметр основания равен двум.

Каждая группа доминирует. В цилиндре из четырёх слоёв находим выход
в заданный слой за ≤2 шага, после чего остаётся ≤2 внутренних шагов.
Нижняя оценка четыре для оптимального основания дана в square_impossible.
"""

from itertools import combinations

from . import unequal_groups


def _coordinates(basis):
    """Метки в порядке чисел, чьи биты задают коэффициенты базиса."""
    labels = [0]
    for vector in basis:
        labels.extend([x ^ vector for x in labels])
    return labels


def _products(r, mul):
    """Выбираем базис так, чтобы для h=r/2 выполнялось h²=h+2.

    Начнём со старшего вектора h≠0,1. Вектор h²+h ненулевой и отличен
    от h. Их можно дополнить до базиса при e≥3 и дать h²+h номер 2.
    """
    h = r // 2
    basis = [h, h ^ mul[h][h]]
    for bit in range(h.bit_length() - 1):
        if 1 << bit not in _coordinates(basis):
            basis.append(1 << bit)
    labels = _coordinates([basis[2], basis[1], *basis[3:], h])
    inverse = [0] * r
    for i, x in enumerate(labels):
        inverse[x] = i
    return [[inverse[mul[x][y]] for y in labels] for x in labels]


def _shifts(r):
    """Заменяем в гиперплоскости метку 3 на 3+h, где h=r/2.

    Для ненулевой разности из гиперплоскости можно выбрать оба слагаемых
    отличными от 3, так как r/2≥4. При добавлении h к такой разности
    используем заменённый элемент. Одного h получить нельзя. Для двух
    других пар групп переносим конструкцию линейными преобразованиями
    h→h+1 и h↔1. Во всех трёх множествах остаются 0 и 2.
    """
    h = r // 2
    shifts = [x if x != 3 else x ^ h for x in range(h)]
    return {
        (0, 1): shifts,
        (0, 2): [x ^ (x // h) for x in shifts],
        (1, 2): [(x & (h - 2)) | (x % 2) * h | (x // h) for x in shifts],
    }


def _cycle(r, mul):
    """Проходим все три группы столбца x одним путём из группы 0 в неё же.

    Значения y идут по коду Грея в указанном базисе из S_01. Для каждого
    y группы идут в порядке 0,2,1, для последнего — 2,1,0. Последняя
    смена y имеет разность 2 из S_12. Смещение концов пути есть последний
    вектор базиса, равный h+3, кроме первого столбца, где он равен 1.

    Связки столбцов x→x+1 в группе 0 добавляют произведения x·(x+1)
    (здесь следующий номер берётся циклически). Вторая половина номеров
    повторяет первую со сдвигом h. При сложении произведений попарно
    остаются h(X+Y)+h² для соседних X,Y из первой половины с концом h.
    Половина имеет чётную длину, сумма телескопируется в h²=h+2.
    Смещения всех путей также дают h+2, поэтому цикл замыкается.
    """
    h = r // 2
    basis = [2, 1, *(1 << j for j in range(2, h.bit_length() - 1)), h + 3]
    usual = _coordinates(basis)
    basis[1], basis[-1] = basis[-1], basis[1]
    first = _coordinates(basis)
    order = []
    start = 0
    for x in range(r):
        labels = usual if x else first
        for i in range(r):
            y = start ^ labels[i ^ (i >> 1)]
            for group in ((0, 2, 1) if i < r - 1 else (2, 1, 0)):
                order.append((group * r + x) * r + y)
        start = y ^ mul[x][(x + 1) % r]
    return order


def candidate(n, k, w):
    """В диапазоне NW≤4096 подходят два двоичных поля, F₈ и F₁₆."""
    r = k // 2
    if w != 4 or r not in (8, 16) or k != 2 * r or n != 3 * r * r:
        return None
    from .group_lift import _binary_field

    mul = _products(r, _binary_field(r)[1])
    groups = [range(i * r * r, (i + 1) * r * r) for i in range(3)]
    adj = [set() for _ in range(n)]
    for i, c in enumerate((0, r // 2, r // 2 + 1)):
        for v in groups[i]:
            x, y = divmod(v % (r * r), r)
            for z, product in enumerate(mul[x]):
                u = (i * r + z) * r + (y ^ product ^ c)
                adj[v].add(u if u != v else v ^ 1)
    shifts = _shifts(r)
    for i, j in combinations(range(3), 2):
        for v in groups[i]:
            for shift in shifts[i, j]:
                u = (v + (j - i) * r * r) ^ shift
                adj[v].add(u)
                adj[u].add(v)
    return unequal_groups._result(n, w, _cycle(r, mul), adj, groups, None)
