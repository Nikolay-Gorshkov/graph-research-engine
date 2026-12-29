"""Оценки диаметра при свободном выборе хорд без построения графа.

От классов колёс с ограничениями симметрии наследуем только верхние
оценки. Построение хорд отделено от вычисления границ.
"""

from .free_model import Bound, Spec


def binary_chords(n: int) -> list[tuple[int, int]]:
    """Паросочетание из НИР v12, теорема 2.1, формула (2.1)."""
    if n < 6 or n % 2:
        raise ValueError("Для двоичного колеса нужно чётное N ≥ 6")
    m = n // 2
    t = m if m % 2 else m - 1
    chords = []
    for i in range(m):
        j = 2 * i % t
        if not i:
            j = t - 2
        elif i == t - 1:
            j = t % m
        x, y = 2 * i, 2 * j + 1
        chords.append((min(x, y), max(x, y)))
    return chords


def _binary(n):
    """Двоичная оценка с достройкой из утверждения 2.2 НИР v12.

    На 2m вершинах дополнение кубического колеса в K_{m,m} регулярно.
    Оно распадается на паросочетания по теореме Холла, поэтому допустима
    любая степень до m. Для нечётного N вставим вершину в ребро цикла.
    Через неё же пропустим K/2−1 рёбер одного добавленного паросочетания
    без концов этого ребра. Из m рёбер доступны хотя бы m−2 ≥ K/2−1.
    Новая вершина имеет степень K. Любой путь исходного кубического колеса
    удлинился не более чем на один шаг, до новой вершины ещё один.
    """
    m = n // 2
    t = m if m % 2 else m - 1
    return 2 * (t - 1).bit_length() + 2 + 2 * (n % 2)


def _capacity(k, d):
    """Сколько вершин покрывает построение со смешанными основаниями."""
    s, opposite = divmod(k, 2)
    if d <= s:
        q, u = divmod(s, d)
        return (2 * q + 3) ** u * (2 * q + 1) ** (d - u - 1) * (2 * q + 1 + opposite)
    q, u = divmod(d - opposite, s)
    return (2 * q + 3) ** u * (2 * q + 1) ** (s - u) * (1 + opposite)


def _radix(n, k):
    """Оценка сверху для допустимого (N,K), обобщение docs/bounds.md §2.

    Пусть s=floor(K/2), r=K mod 2. Если d≤s, распределим s пар шагов
    поровну с округлением между d разрядами. Большие доли идут первыми.
    Если меньшие разряды покрыли [−a,a], очередные t пар ±j(2a+1)
    при 1≤j≤t увеличивают длину покрытия в 2t+1 раз за один шаг.
    Если d>s, распределим d−r ходов между s парами. В разряде с t
    ходами тот же множитель даёт одна пара ±(2a+1) за t повторений.
    Центры выше floor((N−1)/2) заменяем этим пределом. При первом таком
    сдвиге не появляется разрыва и достигается середина цикла (a≥1).
    Повторы удаляем и дополняем свободными парами. При r=1 ещё один
    интервал получается вокруг антипода, проходимого за один ход.
    В первом случае это интервал длины 2a+1 перед последним разрядом,
    во втором — длины всего уже полученного покрытия. Отсюда _capacity.
    """
    left, right = 0, 1
    while _capacity(k, right) < n:
        left, right = right, right * 2
    while right - left > 1:
        mid = (right + left) // 2
        if _capacity(k, mid) >= n:
            right = mid
        else:
            left = mid
    return right


def _ruler_width(n, k):
    """Длина начального отрезка разностной линейки, ноль вне области.

    Нужно K отметок от 0 до m=floor(N/2). Первые a отметок идут подряд,
    затем K−a промежутков длины от 1 до a. Вычитая из очередной отметки
    начальный отрезок, покрываем все положительные разности до m.

    При чётном N достаточно m+1 ≤ a(K−a+1). При нечётном N нужны поровну
    чётные и нечётные отметки. Берём чётное a, допускаем первый промежуток
    любой, остальные нечётные. Последние K−a отметок чередуют чётность.
    Получаются все m от K−1 до (a−1)(K−a+1)+1, поскольку первый промежуток
    может принимать соседние значения, а остальные меняются с шагом два.
    """
    m = n // 2
    if k < 6 or m < k:
        return 0
    if n % 2:
        a = 2 * (k // 4 + 1)
        return a if m <= (a - 1) * (k - a + 1) + 1 else 0
    a = (k + 2) // 2
    return a if m + 1 <= a * (k - a + 1) else 0


def _sum_chords(n, k, a):
    """Колесо диаметра два по разностям отметок, ср. cpp/double_start.hpp.

    Соединяем различные x,y с суммой по модулю N из множества отметок
    (удвоенных при нечётном N). Для любой пары y−x есть разность отметок
    b−a, поэтому x и y соединены через a−x. При совпадении посредника
    с концом есть прямое ребро. Удвоение при нечётном N обратимо.

    Удаление петель снимает по единице степени у их вершин. При нечётном
    N это сами отметки. Их попарное соединение по разной чётности даёт
    новые рёбра с нечётными суммами < N, включая 0–1. Цикл идёт по суммам
    2 и 0, замыкаясь этим ребром. При чётном N каждая чётная отметка 2x
    даёт петли в x и x+m. Корней x хотя бы два (0 и 1). Соединяем x с
    y+m для следующего корня y циклически. При x≠y суммы строго между
    m и 2m. Суммы 1 и 3 задают цикл 0,1,2,−1,4,−3,...,0.
    """
    m = n // 2
    marks = list(range(a))
    extra = m - (k - 1)
    for _ in range(k - a):
        inc = min(extra, a - 1)
        if n % 2:
            inc -= (inc - extra) % 2
        marks.append(marks[-1] + 1 + inc)
        extra -= inc

    pos = [0] * n
    if n % 2:
        repairs = zip([x for x in marks if not x % 2], [x for x in marks if x % 2])
        for i in range(1, m + 1):
            pos[2 * i], pos[n - 2 * i] = 2 * i - 1, 2 * i
        sums = [2 * x for x in marks]
    else:
        roots = [x // 2 for x in marks if not x % 2]
        repairs = ((x, roots[(i + 1) % len(roots)] + m) for i, x in enumerate(roots))
        for i in range(0, n, 2):
            pos[i], pos[(1 - i) % n] = i, i + 1
        sums = marks

    chords = []

    def add(x, y):
        i, j = sorted((pos[x], pos[y]))
        if 1 < j - i < n - 1:
            chords.append((i, j))

    for b in sums:
        for x in range(n):
            y = (b - x) % n
            if x < y:
                add(x, y)
    for x, y in repairs:
        add(x, y)
    return chords


def _radix_chords(n, k):
    d = _radix(n, k)
    s, opposite = divmod(k, 2)
    q, u = divmod(s, d) if d <= s else divmod(d - opposite, s)
    weight = 1
    steps = set()
    for i in range(min(s, d)):
        t = q + (i < u)
        for j in range(1, (t if d <= s else 1) + 1):
            steps.add(min(weight * j, (n - 1) // 2))
        weight *= 2 * t + 1
    for j in range(1, (n + 1) // 2):
        if len(steps) == s:
            break
        steps.add(j)
    steps.remove(1)
    chords = []
    for j in sorted(steps):
        for x in range(n):
            y = (x + j) % n
            chords.append((min(x, y), max(x, y)))
    if opposite:
        chords.extend((x, x + n // 2) for x in range(n // 2))
    return chords


def wheel_chords(n: int, k: int) -> list[tuple[int, int]]:
    """Допустимый старт без перебора. Не обязан достигать лучшей из оценок."""
    if not 3 <= k < n or n * k % 2:
        raise ValueError("Для колеса нужны 3 ≤ K < N и чётное NK")
    if k == 3:
        if n <= 12:
            return [(x, x + n // 2) for x in range(n // 2)]
        if n == 14:
            return [tuple(sorted((x, (x + 5) % n))) for x in range(0, n, 2)]
        return binary_chords(n)
    a = _ruler_width(n, k)
    if a:
        return _sum_chords(n, k, a)
    return _radix_chords(n, k)


def _cubic(n):
    """Конечные свидетельства docs/wheel36.md и три малых построения.

    Для N=10 диаметр два потребовал бы равенства в оценке Мура, значит,
    циклов длины 3, 4 нет. Все хорды имеют длину 4 или 5 вдоль окружности.
    По чётности пяти чётных вершин нужна хорда 0–5 с точностью до поворота.
    Хорды 1–5 и 6–0 заняты по концам, а 1–6 образует цикл длины четыре
    с 0–5. Остаются 1–7 и 6–2, снова цикл длины четыре. Для N≤12 сверху
    хватает противоположных хорд. При N=14 сдвиги 0,−1,2 между долями
    покрывают разностями все остатки по модулю 7, поэтому хватает трёх шагов.
    """
    if n <= 14:
        d = 1 if n == 4 else 2 if n <= 8 else 3
        return Bound(d, d, "Малое кубическое колесо, НИР v12 §2.2 и условие Мура")
    if n <= 64 or n == 70:
        d = 3 if n <= 20 else 4 if n <= 38 else 5
        proof = "граница Мура"
        if n == 22:
            proof = "спектральный запрет равенства Мура"
        elif 40 <= n <= 46:
            proof = "оценка Бюзе n(3,4)=38"
        return Bound(d, d, f"Кубическое колесо, {proof} и конструкция docs/wheel36.md")
    if n in (96, 98, 100, 102, 104, 108, 110, 132, 192, 196, 200, 208):
        d = 6 if n <= 132 else 7
        return Bound(d, d, "Граница Мура и кубическое колесо из docs/wheel36.md")
    if n <= 132:
        return Bound(None, 6 if n <= 88 else 7, "Кубическое колесо из docs/wheel36.md")
    return None


def _de_bruijn(n, k):
    """Достройка графа де Брёйна с сохранением цикла.

    От каждого i проведём рёбра к bi+j по модулю N, 0≤j<b. Входящих
    дуг тоже b, поскольку bi+j пробегает целые от нуля до bN−1 по разу.
    Забудем ориентацию, петли и повторы, добавим исходный цикл. Степень
    не выше h=2b+2. За d ходов можно получить любой остаток из отрезка
    [b^d i, b^d(i+1)−1] (петли пропускаем), поэтому достаточно b^d≥N.

    Доберём рёбра до максимального числа при степенях ≤K. Если остались
    дефициты, выберем две недостающие единицы у x,y (возможно x=y).
    Любая из ≥N−K вершин u вне замкнутой окрестности x насыщена и имеет
    ≥K−h добавленных рёбер. Когда (N−K)(K−h)≥K², одно из них uv ведёт
    за пределы замкнутой окрестности y, иначе она принимала бы ≥K² дуг
    при сумме степеней <K². Заменив uv на xu,yv, противоречим максимуму.
    """
    spare = (k * k + n - k - 1) // (n - k)
    b = (k - 2 - spare) // 2
    if b < 2:
        return None
    d, size = 1, b
    while size < n:
        size *= b
        d += 1
    return d


def wheel_bounds(p: Spec) -> list[Bound]:
    """Дополнительные границы для колеса. Общая оценка Мура применяется отдельно."""
    if p.stage != 1:
        raise ValueError("Для колеса нужен первый этап")
    n, k = p.n, p.k
    if k == n - 1:
        return [Bound(1, 1, "Полное колесо")]
    bounds = []
    if k == 3:
        small = _cubic(n)
        if small:
            bounds.append(small)
    elif (k == 4 and n <= 15) or (k == 5 and n <= 24):
        bounds.append(Bound(2, 2, "Малое колесо, конструкции cpp/search_start.hpp и double_start.hpp"))
    if _ruler_width(n, k):
        bounds.append(Bound(2, 2, "Разностная линейка и замена петель, engine/free_wheel.py"))
    if k <= n // 2:
        bounds.append(Bound(None, _binary(n), "Двоичное колесо и достройка, НИР v12 §§2.2–2.3"))
    if k > 3:
        d = _de_bruijn(n, k)
        if d is not None:
            bounds.append(Bound(None, d, "Граф де Брёйна с циклом и добором рёбер"))
        d = _radix(n, k)
        bounds.append(Bound(2, d, "Разрядные шаги по циклу, обобщение docs/bounds.md §2"))
    return bounds
