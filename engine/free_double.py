"""Два одинаковых цилиндра. Один граф без перебора и оценки его диаметра."""

from math import gcd, isqrt

from .free_model import Spec


def _factors(n: int):
    """Упаковка пропусков колеса и цилиндра одним сдвигом.

    Для чётного N нумеруем вершины ∞ и Z_(N−1). В факторе i вершина ∞
    соединена с i, прочие пары имеют сумму 2i. Последние два фактора
    дают гамильтонов цикл, поскольку их чередование меняет конечную
    метку на 2 по нечётному модулю. При нечётном N используем циклы
    Уолецкого на ∞ и Z_(N−1). В цикле i суммы конечных концов 2i−1
    и 2i, у ∞ соседи i и i−(N−1)/2. Каждое ребро встречается ровно
    в одном цикле. В списке перестановок цикл даёт оба направления.

    Пропуски колеса — первые N−1−K перестановок. Между слоями i,j
    удаляем первые q или q+1 перестановок, где N(W−1)−L=q(W−1)+r.
    Добавочную перестановку используем на r-регулярном кольцевом
    графе слоёв. Если Wr нечётно, N чётно. Тогда берём степень r−1
    и вдоль следующего шага оставляем только одну ориентацию каждой
    пары q-го фактора. Всякая вершина участвует один раз, на выходе
    либо на входе. Множества удаляемых рёбер при сдвиге конечных
    меток на половину числа факторов (циклов) переходят в сохранённые.

    Тем самым первое паросочетание между цилиндрами позволяет пройти
    между копиями за ≤2 шага. Внутри копии 2(K+L)≥NW−1 гарантирует
    общего соседа несмежным вершинам. Добор M — сдвиги всех номеров.
    """
    h = n - 1
    factors = []
    if n % 2:
        for i in range(h // 2):
            cycle = [h, i]
            for j in range(1, h // 2):
                cycle.extend(((i - j) % h, (i + j) % h))
            cycle.append((i - h // 2) % h)
            for sign in (1, -1):
                row = [0] * n
                for j, x in enumerate(cycle):
                    row[x] = cycle[(j + sign) % n]
                factors.append(row)
        shift = h // 4
    else:
        for i in range(h):
            row = [(2 * i - x) % h for x in range(h)] + [i]
            row[i] = h
            factors.append(row)
        cycle = [h, h - 2]
        while len(cycle) < n:
            cycle.append(factors[h - 1 - len(cycle) % 2][cycle[-1]])
        shift = h // 2

    pos = [0] * n
    for j, x in enumerate(cycle):
        pos[x] = j
    permutation = [pos[(x + shift) % h if x < h else h] for x in cycle]
    return factors, pos, permutation


def _packing(p: Spec) -> list[tuple[int, int]]:
    n, w, span = p.n, p.w, p.n * p.w
    factors, pos, permutation = _factors(n)
    pairs = []
    for row in factors[n - 1 - p.k :]:
        for x, y in enumerate(row):
            if x < y:
                pairs.extend((i * n + pos[x], i * n + pos[y]) for i in range(w))

    q, r = divmod(n * (w - 1) - p.l, w - 1)
    for i in range(w):
        for d in range(1, w // 2 + 1):
            j = (i + d) % w
            if 2 * d == w and j < i:
                continue
            extra = d <= r // 2 or (r % 2 and 2 * d == w)
            half = w * r % 2 and d == r // 2 + 1
            for x in range(n):
                missing = {row[x] for row in factors[: q + bool(extra)]}
                if half and x < factors[q][x]:
                    missing.add(factors[q][x])
                pairs.extend((i * n + pos[x], j * n + pos[y]) for y in range(n) if y not in missing)

    result = pairs + [(x + span, y + span) for x, y in pairs]
    for i in range(w):
        for x in range(n):
            t = i * n + permutation[x]
            result.extend((i * n + x, span + (t + j) % span) for j in range(p.m))
    return result


def _symmetric(n, degree):
    """Множество заданной мощности, замкнутое относительно смены знака."""
    shifts = [0] if degree % 2 else []
    for i in range(1, degree // 2 + 1):
        if 2 * i == n:
            shifts.extend((0, i))
        else:
            shifts.extend((i, n - i))
    return shifts


def _quarter(p: Spec, h: int, r: int) -> list[tuple[int, int]]:
    """Два слоя по две клетки размера h. Поворот (i,j)→(j,1−i)
    действует на метках клеток чётной суммы через π из _factors,
    нечётной — через π⁻¹. Два поворота сохраняют метки.

    Внутри клетки степень K−r, любой пропуск поворот переводит в
    ребро. Горизонтальные пары соединяем r сдвигами, вертикальные
    получают повёрнутые дополнения. На первой диагонали берём
    ⌈h/2⌉ сдвигов, на второй — повёрнутое дополнение и при нечётном
    h ещё одно паросочетание. Поскольку наборы сдвигов симметричны,
    два поворота сохраняют и горизонтальные связи, и связи первой
    диагонали. Значит каждое неребро переходит в ребро. Поворот даёт
    нужное паросочетание между цилиндрами, а внутри достаточно
    2(K+L)≥4h−1. Добор делаем свободными сдвигами в тех же координатах.
    """
    factors, pos, pi = _factors(h)
    inverse = [0] * h
    for x, y in enumerate(pi):
        inverse[y] = x

    # Код клетки 2i+j. Положительные и отрицательные степени π
    # используются на соседних клетках по очереди.
    def turn(cell, x):
        return (pi if cell in (0, 3) else inverse)[x]

    def complement(shifts, count):
        unused = [t for t in range(h) if t not in shifts]
        return unused + shifts[: count - len(unused)]

    across = _symmetric(h, r)
    diag = _symmetric(h, (h + 1) // 2)
    vertical = min(h, p.l - len(diag))
    diagonal = p.l - vertical

    # Проходим первую клетку вперёд и вторую назад, замыкая концы
    # двумя рёбрами первого горизонтального сдвига.
    def label(cell, x):
        offset = cell * h
        if cell % 2 == 0:
            return offset + x
        return offset + h - 1 - (x - across[0]) % h

    pairs = []
    for row in factors[h - 1 - (p.k - r) :]:
        for x, y in enumerate(row):
            if x < y:
                for cell in range(4):
                    pairs.append((label(cell, pos[x]), label(cell, pos[y])))

    def links(i, j, shifts, rotate=False):
        for t in shifts:
            for x in range(h):
                y = (x + t) % h
                if rotate:
                    u, v = turn(i ^ 1, x), turn(j ^ 1, y)
                else:
                    u, v = x, y
                pairs.append((label(i, u), label(j, v)))

    links(0, 1, across)
    links(2, 3, across)
    # В ячейке-образе нужна обратная степень π, поэтому в координатах
    # целевых ячеек переставляем обе метки обратным поворотом.
    links(1, 3, complement(across, vertical), True)
    links(0, 2, complement(across, vertical), True)
    links(0, 3, diag + complement(diag, h - len(diag))[: diagonal - len(diag)])
    links(1, 2, complement(diag, diagonal), True)
    pairs += [(x + 4 * h, y + 4 * h) for x, y in pairs]
    for i, j in enumerate((1, 3, 0, 2)):
        for x in range(h):
            t = label(j, turn(i, x))
            pairs.extend((label(i, x), 4 * h + (t + b) % (4 * h)) for b in range(p.m))
    return pairs


def _rotate(mask: int, step: int, size: int, full: int) -> int:
    return ((mask << step) & full) | (mask >> (size - step))


def halves(p: Spec) -> list[tuple[int, int]] | None:
    """Два ряда по W/2 колёс образуют один цилиндр.

    Из W−1 чужих колёс r−1 лежат в той же половине. Отведём на
    них долю L(r−1)/(W−1), округлив с учётом чётности числа концов.
    Остаток соединяет половины. Все эти рёбра тратят одну квоту L.
    В предельном случае W=2 в каждой половине только одно колесо.
    """
    if p.c != 1 or p.w % 2 or not 16 <= p.size <= 128:
        return None
    r = p.w // 2
    degree = max(int(r > 1), p.l * (r - 1) // (p.w - 1))
    degree += p.n * r * degree % 2
    other = p.l - degree
    if not 1 <= other <= p.n * r:
        return None
    return _cyclic(Spec(p.n, p.k, r, degree), other)


def _cyclic(p: Spec, bridges=None) -> list[tuple[int, int]]:
    """Вершина x∈Z_P лежит в слое x mod W, P=NW. Паросочетания
    между копиями имеют вид y=ax+t, где a обратимо, t пробегает T.

    Для симметричных шагов S цилиндра, включая 0, достижимость
    за два шага в другой копии даёт T+(S∪aS) в координате y−ax.
    Внутри копий достаточно покрыть все разности множествами
    S+S и a(S+S) соответственно, с добавкой T−T в обеих копиях.
    Выбираем каждый шаг один раз по числу новых остатков. После
    добавления t приращение T−T содержится в ±(t−T).
    Для чередующихся шагов ±1 считаем обе чётности отдельно.
    Вариант чередования по слоям при L=1 и чётном W в оценку
    покрытия не входит.
    Выбор необратим, расстояния проверяются независимо.
    """
    n, w, size = p.n, p.w, p.n * p.w
    full = (1 << size) - 1
    a = max(2, isqrt(size))
    while gcd(a, size) != 1:
        a += 1
    steps = [w]
    antipode = p.k % 2 or (p.l > 1 and p.l % 2 and n % 2)
    if antipode:
        steps.append(size // 2)
    single = p.l % 2 and (p.l == 1 or not n % 2)
    left = [p.k // 2 - 1, p.l // 2]
    # Шаг 1 соединяет слои. Если он занят паросочетанием, то на
    # нечётном W само оно касается всех соседних слоёв, а на чётном
    # чередуем две разбивки, используя также шаг W−1 на стыке.
    reserved = {1, w - 1} if single and not w % 2 else {1}
    if left[1] and (not single or (not w % 2 and w > 2)):
        steps.append(2 if single else 1)
        left[1] -= 1
        if single:
            reserved = {1}
    masks = []
    for d in range(1, size // 2 + 1):
        masks.append(((1 << d) | (1 << (size - d)), (1 << (d * a % size)) | (1 << (-d * a % size))))
    s = u = 1
    for d in steps:
        x, y = masks[d - 1]
        s |= x
        u |= y
    covered = s
    for d in steps:
        covered |= _rotate(s, d, size, full) | _rotate(s, size - d, size, full)
    for group in (0, 1):
        pool = [
            d
            for d in range(1, (size + 1) // 2)
            if bool(d % w) == group and d not in steps and d not in reserved
        ]
        for _ in range(left[group]):
            best = -1
            for d in pool:
                x, y = masks[d - 1]
                extra = _rotate(s | x, d, size, full) | _rotate(s | x, size - d, size, full)
                gain = (extra & ~covered).bit_count() + ((x | y) & ~(s | u)).bit_count()
                if gain > best:
                    best, chosen, new = gain, d, extra
            steps.append(chosen)
            pool.remove(chosen)
            covered |= new
            x, y = masks[chosen - 1]
            s |= x
            u |= y

    alternate = single and (w % 2 or p.l > 1)
    if alternate:
        # Из чётного x добавляется +1 перед любым шагом из S и −1
        # после любого нечётного шага. Для нечётного x знаки меняются.
        # Учитываем представителей каждого остатка по обеим чётностям.
        odd = s & (full // 3 * 2)
        even_two = covered | _rotate(s, 1, size, full) | _rotate(odd, size - 1, size, full)
        odd_two = covered | _rotate(s, size - 1, size, full) | _rotate(odd, 1, size, full)
        covered = even_two | (odd_two << size)
        image = sum(
            1 << (a * (x % size) % size + x // size * size) for x in range(2 * size) if covered >> x & 1
        )
        # a нечётно. Если x чётно, добавляются a и (−1)^t, для
        # нечётного x — их отрицания, затем все остатки сдвигаются на t.
        cross = []
        for t in range(size):
            sign = 1 if t % 2 == 0 else size - 1
            even = s | u | (1 << a) | (1 << sign)
            odd = s | u | (1 << (size - a)) | (1 << (size - sign))
            cross.append(_rotate(even, t, size, full) | (_rotate(odd, t, size, full) << size))
    else:
        image = sum(1 << (a * x % size) for x in range(size) if covered >> x & 1)
        cross = [_rotate(s | u, t, size, full) for t in range(size)]
    reached = cross[0]
    shifts = [0]
    negative = positive = 1
    pool = list(range(1, size))
    for _ in range(1, p.m if bridges is None else bridges):
        best = -1
        for t in pool:
            add = cross[t]
            diff = _rotate(negative, t, size, full) | _rotate(positive, size - t, size, full)
            if alternate:
                diff |= diff << size
            gain = (
                2 * (add & ~reached).bit_count()
                + (diff & ~image).bit_count()
                + (diff & ~covered).bit_count()
            )
            if gain > best:
                best, chosen, more, delta = gain, t, add, diff
        pool.remove(chosen)
        shifts.append(chosen)
        negative |= 1 << (size - chosen)
        positive |= 1 << chosen
        covered |= delta
        image |= delta
        reached |= more

    label = [(x % w) * n + x // w for x in range(size)]
    pairs = [
        (label[x], label[(x + d) % size])
        for d in steps
        for x in range(size // 2 if 2 * d == size else size)
    ]
    if single:
        if w % 2 or (p.l > 1 and w > 2):
            pairs.extend((label[x], label[x + 1]) for x in range(0, size, 2))
        else:
            for i in range(n):
                pairs.extend((j * n + i, ((j + 1) % w) * n + i) for j in range(i % 2, w, 2))
    return (
        pairs
        + [(x + size, y + size) for x, y in pairs]
        + [(label[x], size + label[(a * x + t) % size]) for x in range(size) for t in shifts]
    )


def _use_packing(p: Spec) -> bool:
    d = (p.n - 1) // 2
    if p.n % 2:
        d -= d % 2
    return p.n - 1 - p.k <= d and p.l >= (p.n - d) * (p.w - 1)


def _quarter_width(p: Spec) -> int:
    if p.w == 2 and p.n >= 6 and p.n % 2 == 0:
        h = p.n // 2
        k0 = h // 2
        k0 += h * k0 % 2
        r = min(h, p.k - k0)
        r -= h * (p.k - r) % 2
        if r >= 1 and p.l >= h - r + (h + 1) // 2:
            return r
    return 0


def guaranteed(p: Spec) -> int | None:
    """Точный диаметр по двум прямым конструкциям, без ограничения на NW.

    Пусть F — перестановка вершин цилиндра, переводящая каждое
    неребро в ребро. Соединим x с F(x) другой копии. Для перехода
    от x к F(y) при x≠y достаточно одного внутреннего ребра, так
    как присутствует xy или F(x)F(y). Суммируя степени цилиндра
    и его образа, получаем 2(K+L)≥NW−1. У несмежных вершин одной
    копии есть общий сосед, поскольку вне них лишь NW−2 вершин.

    В _packing число пропусков внутри колеса и максимальное число
    удалённых перестановок на пару слоёв равны N−1−K и
    ⌈(N(W−1)−L)/(W−1)⌉. Обе величины не больше d из _use_packing.
    По _factors при чётном N первые d факторов сдвигаются на d,
    а при нечётном первые d/2 циклов сдвигаются на d/2. Образы
    всех удалённых рёбер лежат вне удалённой части, даже если
    последний фактор либо цикл был использован лишь частично.
    Остаётся не меньше двух факторов либо одного цикла в колесе.

    В _quarter число k0 — минимальное целое с 2k0≥h−1 и чётным
    hk0. Выбранное r даёт k0≤K−r≤h−1 и чётное h(K−r). На верхней
    границе уменьшение r=h на единицу возможно лишь при K≤2h−2.
    Поэтому к каждой клетке применимо то же разложение _factors.
    Горизонтальные связи с r≥1 замыкают два пути в цикл колеса.
    По условию на L вертикальная степень min(h,L−⌈h/2⌉) не меньше
    h−r, диагональная лежит между ⌈h/2⌉ и h. Значит указанные
    в _quarter повёрнутые дополнения помещаются в обе квоты.

    Для 0≤b<M≤NW паросочетания x→F(x)+b (mod NW) не пересекаются
    по рёбрам. Нижняя граница два следует из неполноты блока.
    Неприменимость этих условий ничего не говорит о других основаниях.
    """
    if p.c != 2 or not (_use_packing(p) or _quarter_width(p)):
        return None
    return 1 if p.degree == p.size - 1 else 2


def use_cyclic(p: Spec) -> bool:
    """Истина ровно для ветви edges, реализованной также в cpp/free_double.hpp."""
    return p.c == 2 and p.size <= 128 and not _use_packing(p) and not _quarter_width(p)


def edges(p: Spec) -> list[tuple[int, int]] | None:
    """Ровно один свидетель для C=2. Ограничиваем затраты на больших входах."""
    if p.c != 2 or p.size > 128:
        return None
    if _use_packing(p):
        return _packing(p)
    if r := _quarter_width(p):
        return _quarter(p, p.n // 2, r)
    return _cyclic(p)
