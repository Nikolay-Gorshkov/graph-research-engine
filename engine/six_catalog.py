"""Полный каталог R_H(3) для четырёх призм. Доказательство в docs/regression_layers.md."""

import hashlib
import time
from itertools import islice, permutations, product

from .layer_design import complement_cycles
from .verify import rebuild

## Меняется при изменении порядка кандидатов или формата состояния.
_MAGIC = b"GRE6-v1"
## Два разбиения у корня и по двенадцать разметок в остальных слоях.
CANDIDATES = 2 * 12**3
## Формула Бёрнсайда для действия S4 на четырёх разметках.
CLASSES = (12**4 + 3 * 12**2 + 6 * 12) // 24
## Два направления выбора третьего слоя на каждую неупорядоченную пару.
_INDICES = tuple((a, b, c, d) for a, b, c, d in permutations(range(4)) if a < b)


def _options(cycle, a):
    """Перечисляет разметки слоя и перенумерации с этим слоем в качестве корня.

    @param cycle Цикл дополнения фиксированного основания.
    @param a Номер слоя.
    """
    for start in range(2):
        for labels in permutations(i for i in range(4) if i != a):
            group = [0] * 6
            for j, v in enumerate(cycle):
                group[v] = labels[((j + start) % 6) // 2]
            order = (a, *dict.fromkeys(group))
            if a == 0 and order != (0, 1, 2, 3):
                continue
            vertices = {}
            for j, v in enumerate(cycle):
                b = group[v]
                c = group[cycle[j - 1]]
                if c == b:
                    c = group[cycle[(j + 1) % 6]]
                vertices[b, c] = a * 6 + v
            yield vertices, tuple(order.index(i) for i in range(4))


def _canonical(selection):
    """Строит соединение и отбрасывает неминимальные образы при смене корня.

    @param selection Разметки четырёх слоёв вместе с их корневыми перенумерациями.
    """
    rows, maps = zip(*selection, strict=True)
    edges = tuple(sorted((rows[a][b, c], rows[b][a, d]) for a, b, c, d in _INDICES))
    for order in maps[1:]:
        mapping = [6 * a + i for a in order for i in range(6)]
        image = tuple(sorted(tuple(sorted((mapping[x], mapping[y]))) for x, y in edges))
        if image < edges:
            return None
    return edges


def _checkpoint(cycle, offset, count):
    """Привязывает курсор к типу задачи, разметке основания и порядку обхода.

    @param cycle Цикл дополнения, однозначно задающий H.
    @param offset Индекс следующего кандидата.
    @param count Число уже выданных классов.
    """
    data = _MAGIC + offset.to_bytes(2) + count.to_bytes(2) + bytes(cycle)
    return data + hashlib.sha256(data).digest()


def batch(job):
    """Возвращает точный пакет или None, если нужно использовать штатный DFS.

    @param job Задание точного поиска для фиксированного основания.
    """
    t, state = job["t"], job["state"]
    if state and not state.startswith(_MAGIC):
        return None  # Не подменяем уже начатый нативный обход.
    if (
        (t["n"], t["k"], t["w"], t["l"], t["ub"]) != (6, 3, 4, 1, 3)
        or t["kind"] != "R"
        or "anchor_length" in job
        or (not state and job["nodes"])
    ):
        if state:
            raise ValueError("Продолжение для четырёх призм вне своей задачи")
        return None
    start = time.monotonic()
    cycles = complement_cycles(rebuild(6, 3, 1, 0, job["h"]))
    if len(cycles) != 1:
        if state:
            raise ValueError("Подменено основание каталога четырёх призм")
        return None
    cycle = cycles[0]
    offset = count = 0
    if state:
        pos = len(_MAGIC)
        offset = int.from_bytes(state[pos : pos + 2])
        count = int.from_bytes(state[pos + 2 : pos + 4])
        if (
            not 0 < offset < CANDIDATES
            or count > min(offset, CLASSES)
            or state != _checkpoint(cycle, offset, count)
        ):
            raise ValueError("Повреждено состояние каталога четырёх призм")
    solutions = []
    nodes = 0
    choices = product(*(_options(cycle, a) for a in range(4)))
    for selection in islice(choices, offset, None):
        nodes += 1
        edges = _canonical(selection)
        if edges is not None:
            solutions.append((3, edges))
        if (
            len(solutions) >= job["limit"]
            or (job["nodes"] and nodes >= job["nodes"])
            or (time.monotonic() - start) * 1000 >= job["ms"]
        ):
            break
    offset += nodes
    count += len(solutions)
    done = offset == CANDIDATES
    if count > CLASSES or (done and count != CLASSES):
        raise ValueError("Число классов не согласуется с формулой Бёрнсайда")
    return dict(
        done=done,
        state=b"" if done else _checkpoint(cycle, offset, count),
        solutions=solutions,
        nodes=nodes,
        leaves=len(solutions),
        pruned=nodes - len(solutions),
        stats=dict(six_catalog=True, symmetry=nodes - len(solutions), ceiling=3),
    )
