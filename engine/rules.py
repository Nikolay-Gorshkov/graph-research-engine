"""Воспроизводимые целочисленные границы. В сертификате всегда указана область."""

from . import (
    bipartite,
    color_obstruction,
    flip_pairs,
    layer_design,
    multipartite,
    prism,
    support_bound,
    tight_layers,
    unequal_groups,
)
from .verify import _edges, metrics, rebuild, validate

## Описания правил, области применения и ссылки на обоснования.
RULES = {}


def rule(key, scope, description, section):
    """Регистрирует область применения и обоснование правила вывода.

    @param key Имя правила в реестре.
    @param scope Типы задач, к которым применимо правило.
    @param description Содержание правила.
    @param section Номер раздела с обоснованием.
    """
    RULES[key] = dict(
        version=1,
        scope=scope,
        description=description,
        proof=f"docs/bounds.md §{section}",
    )


rule("domain", "PQR", "Чётность и ёмкости внутренних и внешних рёбер", 1)
rule("moore", "PQR", "Число маршрутов без немедленного возврата", 2)
rule("moore_two", "PQR", "Исключения при диаметре два и дефекте Мура ноль или один", 2)
rule("defect_two", "PQR", "Отсутствие графа диаметра два при дефекте два и степени от 6 до 50", 2)
rule("dense", "PQR", "Полный граф либо общие соседи у всех несмежных пар", 2)
rule("dual", "P", "Замена хорд их дополнением вне цикла", 2)
rule("monotone_k", "P", "При данном N нижняя граница переносится на меньшие K", 2)
rule("anchor", "P", "Длина самой длинной хорды", 3)
rule("repeat", "PQR", "Лишние маршруты превышают запас Мура", 3)
rule("capacity", "PQR", "Остаточные степени и доступные пары", 3)
rule("supergraph", "PQR", "Расстояния в надграфе всех разрешённых рёбер", 3)
rule("returns", "QR", "Неизбежные возвраты во внутренний слой", "4.1")
rule("far", "QR", "Дальние пары требуют двух внешних рёбер", "4.1")
rule("overlap", "QR", "Вогнутая оценка покрытия замкнутыми окрестностями", "4.2")
rule("family", "QR", "Три копии, N=4K+6, K≥8, 2≤L≤4", "4.4")
rule("three_layers", "QR", "Чётность числа звёзд при W=3, L=2, N=2K+2", "4.6")
rule("multipartite_three", "R", "Три копии полного q-дольного основания с долями m>2q и L=2", "4.6")
rule("flip_pairs", "R", "Нет инволюции для двухшагового покрытия трёх слоёв", "4.6")
rule("prism_pack", "R", "Нет перестановки, вкладывающей дополнение в основание", "4.7")
rule("color_obstruction", "R", "Нет допустимого образа независимого множества в трёх слоях", "4.6")
rule("three_far", "R", "Внутреннее расстояние больше двух при W=3, L=2", "4.6")
rule("tight_layers", "QR", "Спектральный запрет при равенстве числа внешних путей", "4.8")
rule("tight_fixed", "R", "Профили общих соседей и следы фиксированного основания", "4.8")
rule("four_layers", "QR", "Равенство в подсчёте путей при W=4, L=3, N=2K+3", "4.5")
rule("missing_layers", "QR", "Встречные пропуски между слоями требуют общего посредника", "4.9")
rule("bipartite_layers", "R", "Чётность исходящих пар на слоях полного двудольного основания", "4.9")
rule("layer_groups", "QR", "Необходимые размеры групп при L=1 и диаметре три", 9)
rule("triple_count", "QR", "Невозможна двукратная система троек при W≡2 по модулю 3", 9)
rule("link_cycles", "R", "Тип циклов дополнения несовместим с системой троек", 9)
rule("odd_cycles", "R", "Нечётные компоненты дополнения при N=2W−1, K=N−3", 9)
rule("group_capacity", "QR", "Недостаточно переходов даже при выборе наименьшей группы", 9)
rule("group_profiles", "QR", "Несовместимы степени и размеры групп внешних партнёров", "9.6")
rule("square_groups", "QR", "Несовместимы пересечения окрестностей при D(H)=2", "9.6")
rule("near_capacity", "QR", "Размеры групп и разрезы при K=2W−4", 9)
rule("layer_support", "QR", "Расстояния и сравнимость окрестностей смежности слоёв при L=1", 10)
rule("support_deficit", "QR", "Недостаток внешних связей при L=1 и K≤N−3", 10)
rule("cubic_order", "P", "Ограничения порядка кубического графа при диаметрах три и четыре", 2)
rule("segments", "QR", "Разбиение маршрута на внутренние отрезки", 5)
rule("monotone_l", "QR", "При W=2 добавление совершенного паросочетания", 6)
rule("energy", "R", "Целочисленная энергия дальних пар", "4.3")
rule("implicit", "QR", "W=2, L=N−1 либо L=1 при K=N−1 или D(H)=2 и N>2K+1", 7)


def moore(size, degree):
    """Находит наименьшую глубину, при которой граница Мура допускает заданное число вершин.

    @param size Число вершин графа.
    @param degree Степень вершины.
    """
    if type(size) is not int or type(degree) is not int or size < 2 or degree < 1:
        raise ValueError("Для границы Мура нужны целые порядок ≥ 2 и степень ≥ 1")
    if degree == 1 and size > 2:
        raise ValueError("Степень ≤ 1 исключает связность при порядке больше двух")
    if degree == 2:
        return size // 2
    s = t = 1
    s += degree
    step = degree
    while s < size:
        step *= degree - 1
        s += step
        t += 1
    return t


def anchor_min(n, k, t):
    """Оценивает снизу длину самой длинной хорды при заданном пределе диаметра.

    @param n Число вершин в колесе.
    @param k Степень вершины внутри колеса.
    @param t Заданный предел диаметра.
    """
    if any(type(x) is not int or x <= 0 for x in (n, k, t)):
        raise ValueError("Для длины якоря нужны положительные целые параметры")
    return max((k + 1) // 2, ((n // 2) + t - 1) // t)


def dual(n, chords):
    """Возвращает дополнение набора хорд среди всех пар вне цикла.

    @param n Число вершин в колесе.
    @param chords Хорды одной копии колеса.
    """
    if type(n) is not int or n < 4:
        raise ValueError("Для дополнения хорд требуется N ≥ 4")
    selected = _edges(chords, n)
    if any(v - u in (1, n - 1) for u, v in selected):
        raise ValueError("Ребро цикла не является хордой")
    return [
        (u, v) for u in range(n) for v in range(u + 2, n) if (u, v) != (0, n - 1) and (u, v) not in selected
    ]


def far_graph(adj):
    """Находит пары вершин без общего соседа, не соединённые ребром.

    @param adj Списки смежности графа.
    """
    return [
        (x, y)
        for x, nb in enumerate(adj)
        for y in range(x + 1, len(adj))
        if y not in nb and nb.isdisjoint(adj[y])
    ]


def energy(far, v, m):
    """Вычисляет обе части неравенства для целочисленного вектора на графе дальних пар.

    @param far Пары на расстоянии больше двух.
    @param v Целочисленные значения в вершинах.
    @param m Множитель в правой части неравенства.
    """
    return sum((v[a] - v[b]) ** 2 for a, b in far), m * sum(x * x for x in v)


def spectral(n, k, w, l, far):
    """Ищет вектор, нарушающий необходимое условие диаметра два.

    @param n Число вершин в колесе.
    @param k Степень вершины внутри колеса.
    @param w Число одинаковых слоёв.
    @param l Внешняя степень вершины в цилиндре.
    @param far Пары на расстоянии больше двух.
    """
    if not far:
        return
    m = l * l - max(0, n * (w - 1) - (2 * k + 1) * l)
    if m >= n:
        return

    def vectors():
        """Строит целочисленные векторы для проверки энергетической оценки."""
        for a in range(1, min(32, n // 2) + 1):
            yield [n // 4 - min(a * i % n, -a * i % n) for i in range(n)]
        v = [0] * n
        v[far[0][0]] = 1
        for _ in range(10):
            t = [0] * n
            for i, j in far:
                t[i] += v[i] - v[j]
                t[j] += v[j] - v[i]
            v = t
            yield v

    for v in vectors():
        x, y = energy(far, v, m)
        if x > y:
            return dict(left=x, right=y, vector=v, m=m)


def segment_bound(n, k, w, l, cap, t):
    """Оценивает число достижимых внешних вершин по длинам участков пути внутри слоёв.

    @param n Число вершин в колесе.
    @param k Степень вершины внутри колеса.
    @param w Число одинаковых слоёв.
    @param l Внешняя степень вершины в цилиндре.
    @param cap Верхнее ограничение на диаметр основания.
    @param t Проверяемая длина маршрута.
    """
    if 1 <= t <= 3:
        # Развёртка той же рекурсии по числу переходов. Для W=2
        # два перехода возвращают в исходный слой. Из L направлений
        # сразу после перехода допустимы только L−1.
        if t == 1:
            return l
        a = min(n - 1, k) if cap >= 1 else 0
        total = l + 2 * a * l + (l * (l - 1) if w > 2 else 0)
        if t == 2:
            return total
        b = min(n - 1, k * (k - 1)) if cap >= 2 else 0
        one = l * (2 * b + a * a)
        two = a * l * (3 * l - 2) if w > 2 else 0
        return total + one + two + l * (l - 1) ** 2

    # dp[длина,число переходов] после внешнего шага, ещё нет последней внутренней части
    sphere = [1] + [min(n - 1, k * (k - 1) ** (a - 1)) if a <= cap else 0 for a in range(1, t + 1)]
    dp = {(0, 0): 1}
    cross = 0
    for j in range(t + 1):
        for d in range(j, t + 1):
            paths = dp.get((d, j), 0)
            if not paths:
                continue
            for a in range(t - d + 1):
                count = paths * sphere[a]
                if j and (w > 2 or j % 2):
                    cross += count
                if d + a < t:
                    key = d + a + 1, j + 1
                    dp[key] = dp.get(key, 0) + count * (l - int(j > 0 and a == 0))
    return cross


def group_possible(n, k, w, s):
    """Проверяет необходимые условия для наименьшей группы при L=1, W≥4 и K<N−1.

    @param n Число вершин в слое.
    @param k Внутренняя степень.
    @param w Число слоёв.
    @param s Проверяемый размер наименьшей группы от 2 до ⌊N/(W−1)⌋.
    """
    t, h, e = w - 2, k - 1, n - (w - 1) * s
    r = ((w - 3) * s + h - 1) // h
    if (n - s) * r > k * s or (w - 3) * (2 * n - w * s) > h * h + w - 3:
        return False
    # Первое уменьшение требуемого числа соседей обходится в d вершин,
    # каждое последующее в той же группе — в h.
    c = (n - 2 * s + h - 1) // h
    d = n - 2 * s - (c - 1) * h
    g = t * c - min(t, e // d) - max(0, e - t * d) // h
    return s * g + e * r <= k * s


def bound(n, k, w=1, l=0, cap=None, h=None, disabled=()):
    """Получает нижнюю границу диаметра с перечнем применимых правил.

    Для R проверяем предел на самом H, включая быстрые возвраты.
    Для Q без заданного H вывод условный. При публикации граница должна
    охватывать всех оптимальных родителей, что проверяется через P.

    @param n Число вершин в колесе.
    @param k Степень вершины внутри колеса.
    @param w Число одинаковых слоёв.
    @param l Внешняя степень вершины в цилиндре.
    @param cap Верхнее ограничение на диаметр основания.
    @param h Хорды фиксированного колеса в локальной нумерации.
    @param disabled Имена правил, исключённых из расчёта.
    @return Число и основания, на которых оно получено.
    """
    validate(n, k, w, l)
    if cap is not None and (type(cap) is not int or not moore(n, k) <= cap <= n - 1):
        raise ValueError("Предел cap несовместим с параметрами колеса")
    cap = n - 1 if cap is None else cap
    if h is not None:
        adj = rebuild(n, k, 1, 0, h)
        # Выделенный цикл сам даёт верхнюю оценку ⌊N/2⌋.
        if cap < n // 2 and metrics(adj)["diameter"] > cap:
            raise ValueError("Предел cap меньше диаметра фиксированного колеса")
    lb = 1
    cert = []

    def use(key, value, **data):
        """Учитывает активное правило и сохраняет данные для повторной проверки."""
        nonlocal lb
        if key not in disabled:
            cert.append(dict(id=key, v=RULES[key]["version"], lb=value, **data))
            lb = max(lb, value)

    if k + l == n * w - 1:
        use("dense", 1)
        return lb, cert
    use("moore", moore(n * w, k + l))
    if 2 * (k + l) >= n * w - 1:
        use("dense", 2)
    degree = k + l
    defect = degree * degree + 1 - n * w
    excluded = defect == 1 or (defect == 0 and degree not in (3, 7, 57))
    if w == 1:
        if defect == 2 and 6 <= degree <= 50:
            use("defect_two", 3, degree=degree)
        if excluded:
            use("moore_two", 3, defect=defect)
        if k == 3 and n == 22:
            use("cubic_order", 4)
        if k == 3 and 40 <= n <= 46:
            use("cubic_order", 5)
        return lb, cert
    q, r = divmod(l, w - 1)
    target = n * (w - 1)
    p = max(0, n - 1 - k * k)
    mu = int(cap <= 2)
    far = None
    if h is not None and n <= 192 and lb <= 2:
        far = far_graph(adj)
        counts = [0] * n
        for x, y in far:
            counts[x] += 1
            counts[y] += 1
        p = max(counts)
        if not p:
            sets = [sum(1 << x for x in row) | (1 << i) for i, row in enumerate(adj)]
            mu = min((row & sets[j]).bit_count() for i, row in enumerate(sets) for j in range(i))
    if p > l * (l - 1):
        use("far", 3, p=p)
    returns = max((w - 1) * q * q + r * (2 * q + 1), l + p)
    if target > l * (1 + 2 * k) + l * l - returns:
        use("returns", 3, minimum=returns)

    def score(c):
        """Ограничивает вклад слоя в покрытие при заданном числе переходов в него."""
        return 2 * min(n, c * (k + 1) - mu * max(0, c - 1)) - c - c * c

    cover = l * l + (w - 1 - r) * score(q) + r * score(q + 1)
    if cover < target:
        use("overlap", 3, cover=cover, mu=mu, cap=cap)
    if w == 3 and k >= 8 and n == 4 * k + 6 and 2 <= l <= 4 and cap <= 2:
        use("family", 3)
    if far and lb <= 2 and "energy" not in disabled:
        witness = spectral(n, k, w, l, far)
        if witness:
            use("energy", 3, **witness)
    while lb <= 10 and "segments" not in disabled:
        cross = segment_bound(n, k, w, l, cap, lb)
        if cross >= target:
            break
        use("segments", lb + 1, cross=cross, cap=cap)
    # Сначала воспроизводим прежние сертификаты, включая шаги segments.
    if excluded:
        use("moore_two", 3, defect=defect)
    if w == 3 and l == 2 and n == 2 * k + 2:
        if k % 4 in (1, 2):
            use("three_layers", 3)
        elif h is not None and "flip_pairs" not in disabled and flip_pairs.find(adj) == ():
            use("flip_pairs", 3)
    if h is not None and (w, l) == (3, 2) and (n - k) ** 2 > 2 * n:
        groups = multipartite.parts(adj, k)
        if groups:
            use("multipartite_three", 3, parts=len(groups), size=n - k)
    if w == 4 and l == 3 and n == 2 * k + 3:
        use("four_layers", 3)
    if w >= 5 and l == w - 1 and n == 2 * k + w - 1:
        if "tight_layers" not in disabled and tight_layers.impossible(n, k, w):
            use("tight_layers", 3)
        if (
            h is not None
            and lb <= 2
            and "tight_fixed" not in disabled
            and tight_layers.fixed_impossible(adj, w)
        ):
            use("tight_fixed", 3)
    if h is not None and (w, l) == (2, 1) and n <= 2 * k + 1 and n <= 40 and "prism_pack" not in disabled:
        if prism.fixed(adj) == ():
            use("prism_pack", 3)
    if h is not None and (w, l) == (3, 2):
        if far:
            use("three_far", 3)
        if lb <= 2 and n - k >= 5 and "color_obstruction" not in disabled:
            witness = color_obstruction.find(adj)
            if witness is not None:
                use("color_obstruction", 3, **witness)
    if l == 1 and w >= 4:
        if w > n * n + 1 or w == n * n or (w == n * n + 1 and n not in (7, 57)):
            use("layer_support", 6)
        elif (
            w > 2 * n
            or (w % 2 and 2 * (n - w // 2) ** 2 < n)
            or (k < n - 1 and 2 * w > 3 * n)
            or (k < n - 2 and 2 * w == 3 * n)
        ):
            use("layer_support", 5)
        elif w > n + 1:
            use("layer_support", 4)
        if (
            k < n - 2
            and 4 * n < 3 * w
            and 2 * w < 3 * n
            and lb < 5
            and "support_deficit" not in disabled
            and not support_bound.four_possible(n, k, w)
        ):
            use("support_deficit", 5)
    if l == 1 and w >= 4 and k < n - 1:
        if n < 2 * (w - 1) or k < 2 * w - 5 or (k == 2 * w - 5 and n != 2 * (w - 1)):
            use("layer_groups", 4)
        if n >= 2 * (w - 1) and "group_capacity" not in disabled:
            if not any(group_possible(n, k, w, s) for s in range(2, n // (w - 1) + 1)):
                use("group_capacity", 4)
        if k == 2 * w - 4 and "near_capacity" not in disabled:
            if n == 4 * (w - 1) and w != 5:
                if cap == 2 or (h is not None and not far_graph(adj)):
                    use("near_capacity", 4, cap=cap)
            elif (n > 2 * w and n != 3 * (w - 1) and n != 4 * (w - 1)) or (n == 2 * w and w >= 5):
                use("near_capacity", 4)
        if n == 2 * w - 1 and k == n - 3 and h is not None and "odd_cycles" not in disabled:
            lengths = tuple(map(len, layer_design.complement_cycles(adj)))
            odd = sum(length % 2 for length in lengths)
            if odd > 3 or (odd > 1 and 3 in lengths) or (w % 3 == 1 and (odd == 3 or 3 in lengths)):
                use("odd_cycles", 4, cycles=list(lengths))
        if layer_design.applies(n, k, w, l):
            if w % 3 == 2:
                use("triple_count", 4)
            elif h is not None and "link_cycles" not in disabled:
                lengths = tuple(map(len, layer_design.complement_cycles(adj)))
                if layer_design.design(lengths) == ():
                    use("link_cycles", 4, cycles=list(lengths))
        if lb < 4 and "group_profiles" not in disabled and unequal_groups.impossible(n, k, w):
            use("group_profiles", 4)
        if (
            lb < 4
            and "square_groups" not in disabled
            and unequal_groups.square_impossible(n, k, w)
            and (cap == 2 or (h is not None and not far_graph(adj)))
        ):
            use("square_groups", 4, cap=cap)
    if lb <= 2 and l < w - 1 and n * (w - 1 - l) > (w - 1) * (l * l // 2):
        use("missing_layers", 3, deficit=l * l // 2)
    if (
        h is not None
        and lb <= 2
        and (w >= 4 or (w == 2 and n > 40))
        and bipartite.impossible(k, w, l)
        and n == 2 * k
        and all((i ^ j) & 1 for i, row in enumerate(adj) for j in row)
    ):
        use("bipartite_layers", 3, part=k)
    # Не менять выбор mu и состав шагов в старых сертификатах QR.
    if lb < 3 and defect == 2 and 6 <= degree <= 50:
        use("defect_two", 3, degree=degree)
    return lb, cert
