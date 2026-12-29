"""Исключение D≤2 для двух слоёв при (N,K,W,L)=(16,3,2,3).

В своём слое из вершины x за два шага доступны не более 1+3+6=10
вершин по внутренним рёбрам и ещё 3·2=6 по внешним. Для диаметра два
все 16 мест должны быть заняты без повторов. В частности, колесо
не содержит треугольников и четырёхциклов, иначе внутренний шар из
вершины такого цикла был бы меньше десяти.

В графе F соединим пары первого слоя на внутреннем расстоянии больше
двух. Он 6-регулярен. Каждая вершина второго слоя задаёт тройку своих
соседей в первом. Все три пары тройки обязаны быть рёбрами F, и каждое
ребро F обязано войти ровно в одну тройку. Иначе при подсчёте из одного
из концов обнаружится повтор или недостижимая вершина.

Для ребра xy кандидаты на третью вершину — общие соседи x и y в F.
Пустое множество исключает колесо. Если для разных рёбер xy и xz
единственный кандидат один и тот же v, вынужденные тройки xyv и xzv
дважды используют пару xv. Ни одно из этих препятствий не зависит от
нумерации второго слоя или оптимальности основания.
"""

from functools import cache

from .free_model import Spec

_N = 16
_RIM = tuple(((i - 1) % _N, (i + 1) % _N) for i in range(_N))


def _canonical(partner, length):
    """Сравниваем с образами, у которых партнёр нуля имеет номер length."""
    for start, end in enumerate(partner):
        for sign in (-1, 1):
            if sign * (end - start) % _N != length:
                continue
            for i, current in enumerate(partner):
                image = sign * (partner[(start + sign * i) % _N] - start) % _N
                if image != current:
                    if image < current:
                        return False
                    break
    return True


def _wheels():
    """Все классы колёс без циклов длины три и четыре.

    Из хорд минимальной длины t одну можно перенести в (0,t) поворотом
    и отражением. Поэтому первый член лексикографически наименьшего
    списка партнёров равен t. Хорды длины 2 и 3 создают короткие циклы.
    Четырёхцикл с двумя хордами возможен ровно тогда, когда две хорды
    соединяют концы двух рёбер обода. Проверяем это при добавлении второй.
    Остальных коротких циклов нет, так как хорды образуют паросочетание.
    """
    partner = [-1] * _N

    def extend(left, t):
        if not left:
            if _canonical(partner, t):
                yield tuple(partner)
            return
        x = left[0]
        for j, y in enumerate(left[1:], 1):
            if not t <= y - x <= _N - t:
                continue
            if any(partner[i] in _RIM[y] for i in _RIM[x]):
                continue
            partner[x], partner[y] = y, x
            yield from extend(left[1:j] + left[j + 1 :], t)
            partner[x] = partner[y] = -1

    for t in range(4, _N // 2 + 1):
        partner[0], partner[t] = t, 0
        yield from extend(tuple(i for i in range(1, _N) if i != t), t)
        partner[0] = partner[t] = -1


def _far(partner):
    """Маски соседей в графе дальних пар одного колеса."""
    balls = [(1 << i) | (1 << a) | (1 << b) | (1 << partner[i]) for i, (a, b) in enumerate(_RIM)]
    full = (1 << _N) - 1
    return [full ^ (balls[i] | balls[a] | balls[b] | balls[partner[i]]) for i, (a, b) in enumerate(_RIM)]


def _obstruction(far):
    """Номер доказанного препятствия или 0, если проверка не дала запрета."""
    conflict = False
    for neighbors in far:
        pending, forced = neighbors, 0
        while pending:
            bit = pending & -pending
            pending ^= bit
            candidates = neighbors & far[bit.bit_length() - 1]
            if not candidates:
                return 1
            if candidates.bit_count() == 1:
                if candidates & forced:
                    conflict = True
                forced |= candidates
    return 2 if conflict else 0


@cache
def _proof():
    """Подсчёт классов по препятствиям. Неизвестный случай сохраняет порог."""
    missing = collisions = 0
    for partner in _wheels():
        obstruction = _obstruction(_far(partner))
        if not obstruction:
            return missing, collisions, False
        missing += obstruction == 1
        collisions += obstruction == 2
    return missing, collisions, True


def excluded(p: Spec) -> bool:
    """Для указанного цилиндра возвращает True только после полного доказательства."""
    return p == Spec(16, 3, 2, 3) and _proof() == (285, 3, True)
