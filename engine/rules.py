"""Воспроизводимые целочисленные границы. В сертификате всегда указана область."""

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
    if w == 1:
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
            sets = [row | {i} for i, row in enumerate(adj)]
            mu = min(len(row & sets[j]) for i, row in enumerate(sets) for j in range(i))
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
    return lb, cert
