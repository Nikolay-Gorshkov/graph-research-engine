"""Поиск диэдрального переноса между двумя разметками основания."""


def _rows(n, edges, dense):
    """Кодирует у каждой вершины смещения к соседям по модулю n.

    @param n Число позиций цикла.
    @param edges Хорды простого графа.
    @param dense Для плотного графа отводит по байту на каждое возможное смещение.
    """
    if dense:
        rows = [bytearray(n - 1) for _ in range(n)]
        for a, b in edges:
            d = (b - a) % n
            rows[a][d - 1] = rows[b][-d] = 1
        return rows
    rows = [[] for _ in range(n)]
    for a, b in edges:
        d = (b - a) % n
        rows[a].append(d)
        rows[b].append(n - d)
    for row in rows:
        row.sort()
    return rows


def _start(pattern, text):
    """Возвращает первое вхождение образца в удвоенный текст или None.

    @param pattern Строки смещений исходной разметки в выбранном направлении.
    @param text Строки смещений целевой разметки.
    """
    # Префикс-функция и поиск Кнута, Морриса и Пратта.
    n = len(pattern)
    prefix = [0] * n
    j = 0
    for i in range(1, n):
        while j and pattern[i] != pattern[j]:
            j = prefix[j - 1]
        if pattern[i] == pattern[j]:
            j += 1
        prefix[i] = j
    j = 0
    for i, row in enumerate(text + text[:-1]):
        while j and row != pattern[j]:
            j = prefix[j - 1]
        if row == pattern[j]:
            j += 1
            if j == n:
                return i + 1 - n
    return None


def mapping(n, raw, target):
    """Возвращает первое преобразование цикла, переводящее raw в target.

    При повороте строки смещений сдвигаются без изменения. При отражении
    меняется порядок вершин и каждое смещение d заменяется на n−d. Поэтому
    равенство всех строк эквивалентно равенству образа исходного множества
    хорд и целевого множества. Сначала ищем поворот, затем отражение.
    В обоих случаях первое вхождение даёт минимальный сдвиг, что сохраняет
    прежний порядок выбора при нетривиальном стабилизаторе.

    @param n Число вершин основания.
    @param raw Проверенные хорды исходного простого графа.
    @param target Проверенные хорды целевого простого графа.
    @return Список новых номеров вершин в исходном порядке.
    @throws ValueError Если диэдрального переноса нет.
    """
    if len(raw) == len(target):
        if raw == target:
            return list(range(n))
        # У плотных оснований по байту на позицию дешевле списков целых.
        dense = 32 * len(raw) >= n * n
        source = _rows(n, raw, dense)
        dest = _rows(n, target, dense)
        start = _start(source, dest)
        if start is not None:
            return [(i + start) % n for i in range(n)]
        reflected = [source[-i][::-1] if dense else [n - d for d in reversed(source[-i])] for i in range(n)]
        start = _start(reflected, dest)
        if start is not None:
            return [(start - i) % n for i in range(n)]
    raise ValueError("Не найден перенос нумерации")
