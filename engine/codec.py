"""GRE1. Упаковка множества добавленных рёбер и прямой доступ к перестановкам."""

import hashlib
import math
import struct
from functools import lru_cache

import zstandard as zstd


def pairs(edges):
    """Ставит меньший конец каждого ребра первым и сортирует пары.

    @param edges Неориентированные рёбра в нумерации с нуля.
    """
    return tuple(sorted((a, b) if a <= b else (b, a) for a, b in edges))


def ring(n):
    """Возвращает рёбра цикла в порядке возрастания пар.

    @param n Число вершин в колесе.
    """
    return pairs((i, (i + 1) % n) for i in range(n))


def all_edges(n, w, chords, external=()):
    """Копирует цикл и хорды в каждом слое, затем добавляет межслойные рёбра.

    @param n Число вершин в колесе.
    @param w Число одинаковых слоёв.
    @param chords Хорды одной копии колеса.
    @param external Межслойные рёбра в сквозной нумерации.
    """
    inner = ring(n) + tuple(chords)
    return tuple((a + t * n, b + t * n) for t in range(w) for a, b in inner) + tuple(external)


def perm_rank(p):
    """Вычисляет лексикографический номер перестановки с нуля.

    @param p Перестановка чисел от нуля до N − 1.
    """
    remaining = list(range(len(p)))
    code = 0
    for v in p:
        i = remaining.index(v)
        code = code * len(remaining) + i
        remaining.pop(i)
    return code


def perm_at(n, code):
    """Восстанавливает перестановку по факториальной записи её номера.

    @param n Число вершин в колесе.
    @param code Лексикографический номер перестановки.
    """
    digits = []
    for base in range(1, n + 1):
        code, d = divmod(code, base)
        digits.append(d)
    if code:
        raise ValueError("Номер перестановки вне диапазона")
    remaining = list(range(n))
    return [remaining.pop(i) for i in reversed(digits)]


@lru_cache(maxsize=512)
def implicit_count(n):
    """Считает орбиты перестановок по обращению с учётом всех инволюций.

    Обмен двух слоёв заменяет перестановку обратной. Инволюции дают одноэлементные орбиты.

    @param n Число вершин в колесе.
    """
    # S2 отождествляет π и обратную. Итерируем, чтобы не зависеть от стека.
    a, b = 1, 1
    for i in range(2, n + 1):
        a, b = b, b + (i - 1) * a
    return (math.factorial(n) + b) // 2


def implicit_at(n, index):
    """Восстанавливает каноническое паросочетание по номеру класса без перебора предыдущих классов.

    @param n Число вершин в колесе.
    @param index Номер класса с нуля.
    """
    if type(index) is not int or type(n) is not int or n < 1:
        raise ValueError("Размер и номер класса должны быть целыми")
    if not 0 <= index < implicit_count(n):
        raise IndexError("Нет такого класса")
    free = list(range(n))
    p = [0] * n
    while free:
        m = len(free)
        t = free.pop(0)
        if index < implicit_count(m - 1):
            p[t] = t
            continue
        index -= implicit_count(m - 1)
        size = implicit_count(m - 2)
        if index < (m - 1) * size:
            j, index = divmod(index, size)
            v = free.pop(j)
            p[t], p[v] = v, t
            continue
        index -= (m - 1) * size
        num, index = divmod(index, math.factorial(m - 2))
        i = 0
        while num >= len(free) - 1 - i:
            num -= len(free) - 1 - i
            i += 1
        j, k = free[i], free[i + 1 + num]
        p[t], p[k] = j, t
        values = [u for u in free if u != j]
        for x, r in zip((u for u in free if u != k), perm_at(m - 2, index)):
            p[x] = values[r]
        break
    return tuple((i, n + j) for i, j in enumerate(p))


def implicit_rank(n, external):
    """Определяет номер класса паросочетания с точностью до обмена слоями.

    @param n Число вершин в колесе.
    @param external Межслойные рёбра в сквозной нумерации.
    """
    from .verify import _edges

    if type(n) is not int or n < 1:
        raise ValueError("Недопустимый размер паросочетания")
    edges = sorted(_edges(external, 2 * n))
    p = [v - n for _, v in edges]
    if [u for u, _ in edges] != list(range(n)) or sorted(p) != list(range(n)):
        raise ValueError("Ожидалось паросочетание двух колёс")
    inv = [0] * n
    for u, v in enumerate(p):
        inv[v] = u
    if inv < p:
        p, inv = inv, p
    free = list(range(n))
    code = 0
    while free:
        m = len(free)
        t = free.pop(0)
        j, k = p[t], inv[t]
        if j == t:
            continue
        code += implicit_count(m - 1)
        if j == k:
            code += free.index(j) * implicit_count(m - 2)
            free.remove(j)
            continue
        code += (m - 1) * implicit_count(m - 2)
        a, b = free.index(j), free.index(k)
        code += (a * (2 * len(free) - a - 1) // 2 + b - a - 1) * math.factorial(m - 2)
        vals = [x for x in free if x != j]
        code += perm_rank([vals.index(p[x]) for x in free if x != k])
        break
    return code


def sizes(n, k, w, l):
    """Возвращает число разрешённых пар и число рёбер, которые требуется выбрать.

    @param n Число вершин в колесе.
    @param k Степень вершины внутри колеса.
    @param w Число одинаковых слоёв.
    @param l Внешняя степень вершины в цилиндре.
    """
    return (n * (n - 3) // 2, n * (k - 2) // 2) if w == 1 else (n * n * w * (w - 1) // 2, n * w * l // 2)


@lru_cache(maxsize=16)
def offsets(n, w):
    """Считает начальные позиции групп рёбер с общим меньшим концом.

    @param n Число вершин в колесе.
    @param w Число одинаковых слоёв.
    """
    out = [0]
    for i in range(n * w):
        size = max(0, n - i - 2 - (i == 0)) if w == 1 else n * (w - 1 - i // n)
        out.append(out[-1] + size)
    return out


def indices(n, w, edges):
    """Преобразует пары вершин в номера среди разрешённых рёбер.

    @param n Число вершин в колесе.
    @param w Число одинаковых слоёв.
    @param edges Неориентированные рёбра в нумерации с нуля.
    """
    off = offsets(n, w)
    for a, b in edges:
        j = a + 2 if w == 1 else n * (1 + a // n)
        if not (0 <= a < n * w and j <= b < j + off[a + 1] - off[a]):
            raise ValueError("Пара вне разрешённого множества")
        yield off[a] + b - j


def from_indices(n, w, ids):
    """Восстанавливает пары по номерам двоичным поиском по смещениям.

    @param n Число вершин в колесе.
    @param w Число одинаковых слоёв.
    @param ids Возрастающие номера допустимых пар.
    """
    from bisect import bisect_right

    off = offsets(n, w)
    for i in ids:
        a = bisect_right(off, i) - 1
        if not 0 <= a < n * w:
            raise ValueError("Некорректный индекс ребра")
        j = a + 2 if w == 1 else n * (1 + a // n)
        yield a, j + i - off[a]


def colex(ids):
    """Вычисляет номер сочетания в колексикографическом порядке.

    @param ids Возрастающие номера допустимых пар.
    """
    return sum(math.comb(x, i) for i, x in enumerate(ids, 1))


def uncolex(t, r, value):
    """Восстанавливает возрастающую последовательность индексов из номера сочетания.

    @param t Размер множества разрешённых пар.
    @param r Число выбранных пар.
    @param value Номер сочетания с нуля.
    """
    ids = []
    for i in range(r, 0, -1):
        lo, hi = i - 1, t
        while lo + 1 < hi:
            mid = (lo + hi) // 2
            if math.comb(mid, i) <= value:
                lo = mid
            else:
                hi = mid
        value -= math.comb(lo, i)
        t = lo
        ids.append(lo)
    if value:
        raise ValueError("Неверный номер набора")
    return ids[::-1]


def _raw(v):
    """Записывает неотрицательное целое минимальным числом байтов от старшего к младшему.

    @param v Кодируемое целое.
    """
    return v.to_bytes((v.bit_length() + 7) // 8, "big")


def pack(n, k, w, l, edges, *, compress=True):
    """Кодирует хорды или межслойные рёбра в формате GRE1.

    @param n Число вершин в колесе.
    @param k Степень вершины внутри колеса.
    @param w Число одинаковых слоёв.
    @param l Внешняя степень вершины в цилиндре.
    @param edges Неориентированные рёбра в нумерации с нуля.
    @param compress Разрешить сжатие полезной нагрузки.
    @return Байты записи с признаком представления и дополнения.
    """
    t, f = sizes(n, k, w, l)
    if f < 0 or t < f or len(edges) != f:
        raise ValueError("Число рёбер не соответствует параметрам")
    flip = 2 * f > t
    if w == 1 and f >= 256 and 8 * f >= t:
        # Номера допустимых хорд идут подряд внутри строки. Отметки
        # одновременно проверяют уникальность и упорядочивают дополнение.
        used = bytearray(t)
        off = offsets(n, 1)
        for a, b in edges:
            if a > b:
                a, b = b, a
            if not (0 <= a and a + 2 <= b < n and (a or b != n - 1)):
                raise ValueError("Пара вне разрешённого множества")
            used[off[a] + b - a - 2] = 1
        if used.count(1) != f:
            raise ValueError("Повтор ребра")
        ids = [i for i, bit in enumerate(used) if bit != flip]
    else:
        # Полуинтервалы offsets сохраняют порядок пар. Сортируем только
        # их номера, не создавая промежуточного кортежа отсортированных рёбер.
        ids = list(indices(n, w, ((a, b) if a <= b else (b, a) for a, b in edges)))
        used = set(ids)
        if len(used) != f:
            raise ValueError("Повтор ребра")
        ids = [i for i in range(t) if i not in used] if flip else sorted(ids)
    return _pack_ids(n, w, t, ids, flip, compress)


def _pack_ids(n, w, t, ids, flip, compress):
    """Выбирает прежнее представление GRE1 по упорядоченным проверенным индексам."""
    r = len(ids)
    if not r:
        typ, payload = 0, b""
    else:
        width = max(1, ((t - 1).bit_length() + 7) // 8)
        choices = []
        if (t + 7) // 8 >= r * width:
            choices.append((1, b"".join(x.to_bytes(width, "big") for x in ids)))
        if r <= 256:
            choices.append((2, _raw(colex(ids))))
        if t <= (r * width + 1) * 8:
            bits = bytearray((t + 7) // 8)
            for x in ids:
                bits[x // 8] |= 1 << (x % 8)
            choices.append((3, bytes(bits)))
        if w == 2 and r == n:
            p = [b - n for a, b in from_indices(n, w, ids)]
            if sorted(p) == list(range(n)) and all(x // n == i for i, x in enumerate(ids)):
                choices.append((4, _raw(perm_rank(p))))
        if w == 1 and 2 * r == n:
            mates = {}
            for a, b in from_indices(n, w, ids):
                mates[a], mates[b] = b, a
            if len(mates) == n:
                free = list(range(n))
                v = 0
                while free:
                    x = free.pop(0)
                    i = free.index(mates[x])
                    v = v * len(free) + i
                    free.pop(i)
                choices.append((5, _raw(v)))
        if w == 2 and r > n and r // n <= 64:
            m = r // n
            bits = (math.comb(n, m) - 1).bit_length()
            v = 0
            valid = True
            for i in range(n):
                vals = [x - n * i for x in ids[i * m : (i + 1) * m]]
                if not 0 <= vals[0] <= vals[-1] < n:
                    valid = False
                    break
                v = (v << bits) | colex(vals)
            if valid:
                choices.append((6, _raw(v)))
        typ, payload = min(choices, key=lambda p: len(p[1]))
    if compress and len(payload) > 256:
        z = zstd.ZstdCompressor(level=3).compress(payload)
        if len(z) < len(payload):
            typ |= 64
            payload = z
    return b"G1" + bytes([typ | 128 * flip]) + payload


def _unpack(n, k, w, l, buf, *, legacy=False):
    """Читает заголовок GRE1 и проверяет восстановленное множество рёбер.

    @param n Число вершин в колесе.
    @param k Степень вершины внутри колеса.
    @param w Число одинаковых слоёв.
    @param l Внешняя степень вершины в цилиндре.
    @param buf Двоичная запись множества рёбер.
    @param legacy Разрешить чтение прежней версии при переносе данных.
    """
    if len(buf) < 3 or buf[:2] != b"G1":
        raise ValueError("Неизвестный формат")
    t, f = sizes(n, k, w, l)
    flip = bool(buf[2] & 128)
    r = t - f if flip else f
    typ = buf[2] & 63
    payload = buf[3:]
    # Каноническая запись типа 2 никогда не содержит более 256 индексов.
    # Отбрасываем заведомо неверный заголовок до вычисления больших сочетаний.
    if not legacy and typ == 2 and r > 256:
        raise ValueError("Ненормальная форма GRE1")
    if buf[2] & 64:
        size = zstd.frame_content_size(payload)
        if not 0 < size <= max(128, 8 * t):
            raise ValueError("Неверный размер кадра")
        payload = zstd.ZstdDecompressor().decompress(payload, max_output_size=8 * t, allow_extra_data=False)
    v = int.from_bytes(payload, "big") if typ in (2, 4, 5, 6) else 0
    if typ == 0 and not payload:
        ids = []
    elif typ == 1:
        width = max(1, ((t - 1).bit_length() + 7) // 8)
        if len(payload) != width * r:
            raise ValueError("Неверная длина записи")
        ids = [int.from_bytes(payload[i : i + width], "big") for i in range(0, len(payload), width)]
    elif typ == 2:
        ids = uncolex(t, r, v)
    elif typ == 3:
        if len(payload) != (t + 7) // 8:
            raise ValueError("Неверная ширина битовой маски")
        ids = [i for i in range(t) if payload[i // 8] & (1 << (i % 8))]
    elif typ == 4 and w == 2:
        ids = [i * n + j for i, j in enumerate(perm_at(n, v))]
    elif typ == 5 and w == 1:
        digits = []
        for base in range(1, n, 2):
            v, d = divmod(v, base)
            digits.append(d)
        free = list(range(n))
        edges = [(free.pop(0), free.pop(i)) for i in reversed(digits)]
        ids = list(indices(n, w, edges))
    elif typ == 6 and w == 2:
        m = r // n
        bits = (math.comb(n, m) - 1).bit_length()
        mask = (1 << bits) - 1
        ids = [i * n + j for i in range(n) for j in uncolex(n, m, (v >> ((n - i - 1) * bits)) & mask)]
    else:
        raise ValueError("Неизвестный код")
    if len(ids) != r or sorted(set(ids)) != ids:
        raise ValueError("Неверная мощность набора")
    if any(i < 0 or i >= t for i in ids):
        raise ValueError("Недопустимый индекс ребра")
    # Индексы уже отсортированы, уникальны и имеют правильную мощность.
    # Поэтому перевод в пары и обратно тождественен. Проверяем выбор
    # дополнения и канонические байты до распаковки самих пар.
    if not legacy and (
        flip != (2 * f > t)
        or _pack_ids(n, w, t, ids, flip, False) != buf[:2] + bytes([buf[2] & ~64]) + payload
    ):
        raise ValueError("Ненормальная форма GRE1")
    if flip:
        omit = set(ids)
        ids = [i for i in range(t) if i not in omit]
    if w == 1 and len(ids) >= 256 and 8 * len(ids) >= t:
        off = offsets(n, 1)
        a = 0
        edges = []
        for i in ids:
            while off[a + 1] <= i:
                a += 1
            edges.append((a, a + 2 + i - off[a]))
        return tuple(edges)
    return tuple(from_indices(n, w, ids))


# Ключ содержит все байты записи. Храним не более двух неизменяемых
# колёс штатного размера, не кешируя ошибки, статус или данные реестра.
_wheel = lru_cache(maxsize=2, typed=True)(_unpack)


def unpack(n, k, w, l, buf, *, legacy=False):
    """Декодирует запись GRE1, сообщая о нарушениях формата через ValueError.

    @param n Число вершин в колесе.
    @param k Степень вершины внутри колеса.
    @param w Число одинаковых слоёв.
    @param l Внешняя степень вершины в цилиндре.
    @param buf Двоичная запись множества рёбер.
    @param legacy Разрешить чтение прежней версии при переносе данных.
    @return Упорядоченные пары концов добавленных рёбер.
    """
    try:
        if (
            legacy is False
            and type(buf) is bytes
            and len(buf) <= 65536
            and type(n) is type(k) is type(w) is type(l) is int
            and w == 1
            and 4 <= n <= 256
            and n * (k - 2) > 512
        ):
            return _wheel(n, k, w, l, buf)
        return _unpack(n, k, w, l, buf, legacy=legacy)
    except (zstd.ZstdError, IndexError, OverflowError, TypeError) as error:
        raise ValueError("Повреждён код GRE1") from error


def fingerprint(n, k, w, l, edges, wire=None):
    """Вычисляет 16-байтовый индекс записи. При совпадении ключей требуется сравнение рёбер.

    @param n Число вершин в колесе.
    @param k Степень вершины внутри колеса.
    @param w Число одинаковых слоёв.
    @param l Внешняя степень вершины в цилиндре.
    @param edges Неориентированные рёбра в нумерации с нуля.
    @param wire Готовая запись GRE1, если она уже вычислена.
    """
    raw = wire if wire is not None and not wire[2] & 64 else pack(n, k, w, l, edges, compress=False)
    return hashlib.sha256(raw).digest()[:16]


def digest(n, k, w, l, h, e):
    """Связывает параметры задачи с обоими двоичными представлениями рёбер контрольной суммой.

    @param n Число вершин в колесе.
    @param k Степень вершины внутри колеса.
    @param w Число одинаковых слоёв.
    @param l Внешняя степень вершины в цилиндре.
    @param h Двоичная запись хорд.
    @param e Двоичная запись внешних рёбер или пустая строка байтов.
    """
    return hashlib.sha256(struct.pack(">IIIIQ", n, k, w, l, len(h)) + h + e).digest()


def virtual_at(n, l, index):
    """Строит представителя двухслойного каталога для паросочетания или его дополнения.

    Для L = N − 1 номера задаются по пропущенным рёбрам полного двудольного графа.

    @param n Число вершин в колесе.
    @param l Внешняя степень вершины в цилиндре.
    @param index Номер класса с нуля.
    """
    if type(l) is not int:
        raise ValueError("Нужна целая внешняя степень")
    omitted = implicit_at(n, index)
    if l == 1:
        return omitted
    if l != n - 1:
        raise ValueError("Этот каталог нельзя индексировать перестановками")
    # Дополнение меняет лексикографический порядок. Удаляем больший образ.
    inv = sorted((b - n, n + a) for a, b in omitted)
    return tuple((i, j + n) for i in range(n) for j in range(n) if inv[i][1] != j + n)


def virtual_rank(n, l, external):
    """Находит номер класса в неявном каталоге при L = 1 или L = N − 1.

    @param n Число вершин в колесе.
    @param l Внешняя степень вершины в цилиндре.
    @param external Межслойные рёбра в сквозной нумерации.
    """
    from .verify import _edges

    if type(n) is not int or n < 1 or type(l) is not int:
        raise ValueError("Нужны целые параметры каталога")
    if l == 1:
        return implicit_rank(n, external)
    full = {(i, j + n) for i in range(n) for j in range(n)}
    e = _edges(external, 2 * n)
    if len(e) != n * (n - 1) or l != n - 1 or not e <= full:
        raise ValueError("Некорректное дополнение паросочетания")
    return implicit_rank(n, full - e)
