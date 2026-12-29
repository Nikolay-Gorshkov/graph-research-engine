"""Два уровня паросочетаний при N=th, h≥4, t≥2, L≥t(W−1).

Берём упаковку из prism на h вершинах максимально допустимой степени.
D — её дополнение степени b=2⌊h/4⌋+⌊(h mod 4)/2⌋+[h≡3 mod 4].
Точнее, для остатков 0,1,2,3 при h=4r+s степени равны 2r,2r,2r+1,2r+2.
В каждом слое t копий D. Между любыми двумя из Wt копий ставим
паросочетание p в одном из направлений. Двухшаговая достижимость
внутри пары копий уже доказана упаковкой p. В самой D она следует
из 2b>h−2. Внутреннюю степень b+t−1 и внешнюю t(W−1) можно увеличивать
независимо вплоть до полных с соблюдением чётности.

Для W=L=2 и h=4r+1≥9 получаем минимальную степень K=2r+1 при
D(H)=D=2. Действительно, из подсчёта целей в чужом слое N≤4K+2,
и при равенстве не должно быть ни одного совпадения. Но замкнутые
окрестности двух внешних соседей пересекаются в основании диаметра 2.
Исключение h=5 существенно. Базовый кубический граф на 10 вершинах
не имеет гамильтонова цикла.
"""

from itertools import combinations

from . import prism


def _degree(h):
    return h - 1 - (2 * (h // 4) - (h % 4 == 0))


def parts(n, k, w, l):
    """Ищет размер копии и кратность без построения рёбер."""
    if w < 2 or n <= 2 * k + 1 or n * k % 2 or n * w * l % 2 or not 2 * (w - 1) <= l <= n * (w - 1):
        return None
    if (w == 2 and l == n - 1) or (w > 16 and l > (n - 1) * (w - 1)):
        return None
    for t in range(2, min(l // (w - 1), n // 4, k) + 1):
        h, rem = divmod(n, t)
        if not rem and (h, t, k) != (5, 2, 3) and k >= _degree(h) + t - 1:
            return h, t
    return None


def _cycle(h, t):
    """Укладывает t копий на один цикл в порядке выбранных переходов.

    В D идём по парам (1,2) в прямом порядке блоков и (0,3) в обратном.
    При s=2 вставляем второй хвост между двумя чётными номерами в конце
    прямого прохода. Остальной хвост соединяет два нечётных. При s=3
    на концах хвоста стоят номера 4r и 4r+2. Все эти рёбра отсутствуют
    в упаковке. При t≥3 раскрываем каждую копию по ребру 1–2, переходы
    по кольцу используют p(1)=2.

    При t=2 нужно одно паросочетание сразу для обоих переходов. Для
    первого пути с концами 2,1 нужны концы 3,2 во второй копии.
    Разрезаем цикл после 2 и 3 и связываем их следующих соседей.
    Это 5 и 4r при s≠0 либо 5 и 1 при s=0. При h=6 это два хвоста.
    При h=7 связываем предыдущих соседей 1,0. При h=4 используем
    отдельно ребро 0–2 и его образ 1–3.
    """
    r, s = divmod(h, 4)
    end = 4 * r
    seq = [4 * a + i for a in range(r) for i in (1, 2)]
    if s == 2:
        seq.append(end + 1)
    seq.extend(4 * a + i for a in reversed(range(r)) for i in (0, 3))
    seq.extend(range(end, end + (1 if s == 2 else s)))
    path = seq[1:] + [1]
    if t >= 3:
        return [a * h + i for a in range(t) for i in path]
    if h == 4:
        return [0, 3, 1, 2, 7, 4, 6, 5]
    if h == 5:
        # K=4. Ребро 7–0 даёт второе паросочетание, p(0+1)=2.
        return [0, 2, 1, 4, 3, 5, 8, 9, 6, 7]
    j = seq.index(3)
    second = [2, 1] + seq[:j:-1] + seq[2 : j + 1]
    if h == 7:
        second = seq[1:j] + [1] + seq[:j:-1] + [3]
    return path + [h + i for i in second]


def _links(count, copies, p, degree):
    """Достраивает переходы между частями до заданной одинаковой степени.

    Каждая часть состоит из copies копий по h вершин. Циклические сдвиги
    номеров копий и меток перед применением p дают факторизацию полного
    двудольного графа. Первые copies паросочетаний меняют только копию
    перед применением p и покрывают все пары копий.

    После полных паросочетаний остаток r<count−1 получаем на кольце
    частей расстояниями 1…⌊r/2⌋, при нечётном r и чётном count добавляем
    антиподы. При обоих нечётных размер части чётен. Берём половину
    последнего паросочетания по кольцу, из чётных меток в нечётные
    (для h нечётного используем чётность номера копии). Чтобы при чётном
    h обеспечить этот переход, последнюю перестановку до p выбираем
    как сдвиг на h/2 в нумерации, где вторая половина списка содержит
    антиподы четвёрок и взаимно заменяет хвосты. Тогда после p получаем
    обратное вращение четвёрок и обмен хвостов.
    """
    h = len(p)
    full, rem = divmod(degree, count - 1)
    half = count % 2 and rem % 2
    order = list(range(h))
    if half and h % 2 == 0:
        front = [x for x in range(h - h % 4) if x % 4 < 2]
        order = front + ([h - 2] if h % 4 else []) + [x + 2 for x in front] + ([h - 1] if h % 4 else [])
    shifts = [(s, f) for s in range(h) for f in range(copies)]
    if half:
        shifts.remove((1, 1) if h % 2 else (h // 2, 0))
        shifts.append((1, 1) if h % 2 else (h // 2, 0))
    for a, b in combinations(range(count), 2):
        d = min(b - a, count - b + a)
        if count > 2 and b - a == count - 1:
            a, b = b, a
        extra = d <= rem // 2 + half or (rem % 2 and 2 * d == count)
        for j in range(full + int(extra)):
            s, f = shifts[-1 if j == full else j]
            for i in range(copies):
                start = (a * copies + i) * h
                end = (b * copies + (i + f) % copies) * h
                for z, x in enumerate(order):
                    if j == full and half and d == 1 and (i if h % 2 else x) % 2:
                        continue
                    yield start + x, end + p[order[(z + s) % h]]


def candidate(n, k, w, l):
    """Строит оптимальные колесо и цилиндр, если есть подходящий делитель N."""
    params = parts(n, k, w, l)
    if params is None:
        return None
    h, t = params
    base = _degree(h)
    holes, p, _ = prism._packing(h, h - 1 - base)
    pos = [0] * n
    for i, x in enumerate(_cycle(h, t)):
        pos[x] = i
    chords = []

    def add(x, y):
        i, j = sorted((pos[x], pos[y]))
        if 1 < j - i < n - 1:
            chords.append((i, j))

    for x, y in combinations(range(h), 2):
        if not (holes[x] >> y) & 1:
            for a in range(0, n, h):
                add(a + x, a + y)
    for x, y in _links(t, 1, p, k - base):
        add(x, y)
    external = tuple((x // n * n + pos[x % n], y // n * n + pos[y % n]) for x, y in _links(w, t, p, l))
    return tuple(chords), external
