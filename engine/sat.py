"""Ограниченные пороговые задачи P, Q, R и повторная проверка их артефактов."""

from __future__ import annotations

import json
import zlib
from collections import deque
from itertools import combinations
from threading import Timer
from time import monotonic

from pysat.card import CardEnc, EncType
from pysat.solvers import Solver


class _Budget(Exception):
    """Сигнал исчерпания бюджета построения формулы. Разрешимость остаётся неизвестной."""


## Верхний предел числа дизъюнктов при построении модели.
_MAX_CLAUSES = 220_000
## Максимальный размер данных свидетельства в байтах.
_MAX_BYTES = 32 * 1024**2
## Литерал, принудительно установленный в истину.
_TRUE = 1
## Отрицание первого литерала.
_FALSE = -1


def _check_spec(n, k, w, l, h, cap, target):
    """Проверяет параметры задачи, порог и совместимость фиксированного основания.

    @param n Число вершин в колесе.
    @param k Степень вершины внутри колеса.
    @param w Число одинаковых слоёв.
    @param l Внешняя степень вершины в цилиндре.
    @param h Хорды фиксированного колеса в локальной нумерации.
    @param cap Верхнее ограничение на диаметр основания.
    @param target Проверяемый порог диаметра.
    """
    if any(type(x) is not int for x in (n, k, w, l, cap, target)):
        raise ValueError("Ожидались целочисленные параметры")
    if n < 4 or not 3 <= k < n or n * k % 2:
        raise ValueError("Недопустимые параметры колеса")
    if w < 1 or (w == 1 and (l or h)) or (w > 1 and not 1 <= l <= n * (w - 1)) or n * w * l % 2:
        raise ValueError("Недопустимые параметры цилиндра")
    if target < 1 or (w > 1 and h is None and cap < 1):
        raise ValueError("Порог должен быть положительным")
    fixed = None
    if w > 1 and h is not None:
        fixed = []
        seen = set()
        degree = {}
        for u, v in h:
            if type(u) is not int or type(v) is not int:
                raise ValueError("Номера вершин должны быть целыми")
            if u > v:
                u, v = v, u
            if not (0 <= u < v < n and 1 < v - u < n - 1) or (u, v) in seen:
                raise ValueError("Некорректная хорда фиксированного колеса")
            seen.add((u, v))
            fixed.append((u, v))
            for x in (u, v):
                degree[x] = degree.get(x, 0) + 1
        if len(degree) != n or set(degree.values()) != {k - 2}:
            raise ValueError("Нарушена квота хорд фиксированного колеса")
        fixed.sort()
    return dict(n=n, k=k, w=w, l=l, h=fixed, cap=cap, target=target)


def _kind(spec):
    """Определяет тип P, Q или R по параметрам запроса.

    @param spec Проверенные параметры пороговой задачи.
    """
    return "P" if spec["w"] == 1 else "Q" if spec["h"] is None else "R"


class _Model:
    """Кодирует допустимые рёбра, квоты и достижимость в конъюнктивной нормальной форме.

    Номер 1 зарезервирован для истины, −1 для лжи.
    """

    def __init__(self, spec, deadline=float("inf")):
        """Резервирует первый номер для истины и создаёт пустые таблицы переменных.

        @param spec Проверенные параметры пороговой задачи.
        @param deadline Предельная отметка монотонных часов.
        """
        ## Параметры проверяемого порога.
        self.spec = spec
        ## Конец бюджета времени по монотонным часам.
        self.deadline = deadline
        ## Дизъюнкты в порядке добавления.
        self.clauses = [[_TRUE]]
        ## Последний выданный номер переменной.
        self.top = 1
        ## Переменные хорд, общие для всех копий колеса.
        self.x = {}
        ## Переменные межслойных рёбер.
        self.y = {}

    def check(self):
        """Контролирует время и объём построенной формулы."""
        if len(self.clauses) > _MAX_CLAUSES:
            raise _Budget("Лимит числа дизъюнктов")
        if monotonic() >= self.deadline:
            raise _Budget("Лимит времени при построении")

    def fresh(self):
        """Выделяет следующий номер булевой переменной."""
        self.top += 1
        if not (self.top & 511):
            self.check()
        return self.top

    def quota(self, incident, demand):
        """Задаёт точное число выбранных рёбер, инцидентных одной вершине.

        @param incident Списки литералов рёбер у каждой вершины.
        @param demand Требуемое число выбранных рёбер у вершины.
        """
        for row in incident:
            self.check()
            cnf = CardEnc.equals(row, bound=demand, top_id=self.top, encoding=EncType.seqcounter)
            self.top = max(self.top, cnf.nv)
            self.clauses.extend(cnf.clauses)

    def both(self, a, b):
        """Строит литерал для совместного выполнения двух условий.

        @param a Первый литерал.
        @param b Второй литерал.
        """
        if a == _FALSE or b == _FALSE:
            return _FALSE
        if a == _TRUE or a == b:
            return b
        if b == _TRUE:
            return a
        z = self.fresh()
        self.clauses.extend(([-z, a], [-z, b], [z, -a, -b]))
        return z

    def any_of(self, terms, required):
        """Кодирует дизъюнкцию вариантов с учётом констант.

        @param terms Литералы возможных продолжений.
        @param required Требование истинности дизъюнкции.
        """
        if _TRUE in terms:
            return _TRUE
        terms = list(dict.fromkeys(t for t in terms if t != _FALSE))
        if required:
            self.clauses.append(terms)
            return _TRUE
        if len(terms) <= 1:
            return terms[0] if terms else _FALSE
        z = self.fresh()
        self.clauses.append([-z, *terms])
        self.clauses.extend([z, -t] for t in terms)
        return z

    def diameter(self, adj, threshold):
        """Кодирует достижимость всех вершин за ограниченное число шагов.

        @param adj Списки смежности графа.
        @param threshold Максимальное число шагов.
        """
        size = len(adj)
        threshold = min(threshold, size - 1)
        if threshold == 1:
            for i, j in combinations(range(size), 2):
                if adj[i][j] != _TRUE:
                    self.clauses.append([adj[i][j]])
            return
        memo = {1: adj}

        def layer(radius):
            """Вычисляет литералы достижимости для очередного радиуса."""
            if radius in memo:
                return memo[radius]
            a, b = layer(radius // 2), layer((radius + 1) // 2)
            result = [[_TRUE] * size for _ in range(size)]
            for u in range(size):
                self.check()
                for v in range(u + 1, size):
                    if b[u][v] == _TRUE:
                        continue
                    # Путь длины <= radius можно разрезать с допуском
                    # нулевых участков. Короче уже известного шара b
                    # соответствуют промежуточные точки u и v.
                    terms = [b[u][v]]
                    for z in range(size):
                        if z != u and z != v:
                            t = self.both(a[u][z], b[z][v])
                            if t == _TRUE:
                                terms = [_TRUE]
                                break
                            if t != _FALSE:
                                terms.append(t)
                    result[u][v] = result[v][u] = self.any_of(terms, radius == threshold)
            memo[radius] = result
            return result

        layer(threshold)
        self.check()

    def build(self):
        """Формирует общие переменные хорд для всех слоёв и ограничения на внешние рёбра."""
        s = self.spec
        n, w, h = s["n"], s["w"], s["h"]
        size = n * w
        if size > 128:
            raise _Budget("Встроенная SAT-модель рассчитана на NW ≤ 128")
        self.check()
        wheel = [[_FALSE] * n for _ in range(n)]
        for i in range(n):
            wheel[i][i] = wheel[i][(i + 1) % n] = wheel[(i + 1) % n][i] = _TRUE
        if h is None:
            rows = [[] for _ in range(n)]
            for i, j in combinations(range(n), 2):
                if wheel[i][j] == _FALSE:
                    x = self.x[i, j] = self.fresh()
                    wheel[i][j] = wheel[j][i] = x
                    rows[i].append(x)
                    rows[j].append(x)
            self.quota(rows, s["k"] - 2)
            self.diameter(wheel, s["target"] if w == 1 else s["cap"])
        else:
            for i, j in h:
                wheel[i][j] = wheel[j][i] = _TRUE
        if w > 1:
            adj = [[_FALSE] * size for _ in range(size)]
            rows = [[] for _ in range(size)]
            for i in range(size):
                offset = (i // n) * n
                # Те же самые идентификаторы X во всех диагональных блоках.
                adj[i][offset : offset + n] = wheel[i % n]
                for j in range(offset + n, size):
                    y = self.y[i, j] = self.fresh()
                    adj[i][j] = adj[j][i] = y
                    rows[i].append(y)
                    rows[j].append(y)
            self.quota(rows, s["l"])
            self.diameter(adj, s["target"])
        self.check()

    def edges(self, assignment):
        """Восстанавливает выбранные рёбра по удовлетворяющему набору значений.

        @param assignment Набор значений переменных, полученный от решателя.
        """
        positives = {a for a in assignment if a > 0}
        chords = self.spec["h"] or [e for e, v in self.x.items() if v in positives]
        external = [e for e, v in self.y.items() if v in positives]
        return chords, external


def _artifact(model, status, certificate):
    """Упаковывает описание запроса и свидетельство решателя для отдельной проверки.

    @param model Построенная булева модель задачи.
    @param status Статус пороговой задачи.
    @param certificate Данные решения или вывода противоречия.
    """
    payload = dict(
        params=model.spec,
        status=status,
        clauses=model.clauses,
        assignment=certificate if status == "SAT" else [],
        proof=certificate if status == "UNSAT" else [],
    )
    raw = json.dumps(payload, separators=(",", ":"), ensure_ascii=True).encode("ascii")
    if len(raw) > _MAX_BYTES:
        return b""
    return b"GRE-SAT1\n" + zlib.compress(raw, 1)


def solve(n, k, w=1, l=0, h=None, cap=2, target=2, ms=200, conflicts=20000):
    """Проверяет существование графа с диаметром не выше порога в пределах бюджета.

    В задаче Q ограничение cap относится к колесу, а target к цилиндру.
    Для R задано одно основание. Прерывание оставляет статус UNKNOWN.

    @param n Число вершин в колесе.
    @param k Степень вершины внутри колеса.
    @param w Число одинаковых слоёв.
    @param l Внешняя степень вершины в цилиндре.
    @param h Хорды фиксированного колеса в локальной нумерации.
    @param cap Верхнее ограничение на диаметр основания.
    @param target Проверяемый порог диаметра.
    @param ms Бюджет времени в миллисекундах.
    @param conflicts Лимит конфликтов решателя.
    @return Статус решения, статистика и доступное свидетельство.
    """
    started = monotonic()
    spec = _check_spec(n, k, w, l, h, cap, target)
    if type(ms) is not int or type(conflicts) is not int or ms < 0 or conflicts < 0:
        raise ValueError("Бюджеты должны быть неотрицательными целыми числами")
    model = _Model(spec, started + ms / 1000)
    stats = dict(kind=_kind(spec), backend="glucose4")
    result = dict(status="UNKNOWN", chords=[], external=[], stats=stats, artifact=b"")
    try:
        model.build()
        stats["build_ms"] = round((monotonic() - started) * 1000, 3)
        with Solver(name="g4", with_proof=True) as solver:
            solver.append_formula(model.clauses)
            if conflicts:
                solver.conf_budget(conflicts)
            left = model.deadline - monotonic()
            if left <= 0:
                raise _Budget("Лимит времени при загрузке формулы")
            timer = Timer(left, solver.interrupt)
            timer.daemon = True
            timer.start()
            try:
                sat = solver.solve_limited(expect_interrupt=True)
            finally:
                # Объект решателя должен жить до завершения вызова interrupt.
                timer.cancel()
                timer.join()
            stats.update(solver.accum_stats())
            if sat is None:
                raise _Budget("Решатель прерван по времени или числу конфликтов")
            if sat:
                certificate = solver.get_model()
                result["chords"], result["external"] = model.edges(certificate)
                result["status"] = "SAT"
            else:
                certificate = solver.get_proof() or []
                # Даже противоречие, выявленное при загрузке, должно
                # проверяться выводом пустого дизъюнкта.
                if "0" not in certificate:
                    certificate.append("0")
                result["status"] = "UNSAT"
                stats["proof_lines"] = len(certificate)
        result["artifact"] = _artifact(model, result["status"], certificate)
        if not result["artifact"]:
            stats["reason"] = "Артефакт превышает 32 МиБ до сжатия"
    except _Budget as exc:
        stats["reason"] = str(exc)
    stats.update(
        variables=model.top,
        clauses=len(model.clauses),
        edges_x=len(model.x),
        edges_y=len(model.y),
        elapsed_ms=round((monotonic() - started) * 1000, 3),
    )
    return result


def _rup_line(line, top):
    """Разбирает строку добавления или удаления дизъюнкта в свидетельстве GRE-SAT1.

    Разрешены десятичные ненулевые литералы без ведущих нулей, пробел
    и табуляция как разделители, конечный 0. Префикс d обозначает
    удаление непустого дизъюнкта. После противоречия допустимы только
    такие удаления, поскольку Glucose может дописать их при очистке.

    @param line Строка вывода решателя.
    @param top Наибольший допустимый номер переменной.
    """
    if (
        not isinstance(line, str)
        or not line.isascii()
        or any(ch.isspace() and ch not in " \t" for ch in line)
    ):
        raise ValueError("Неверная строка RUP")
    words = line.split()
    deletion = words[:1] == ["d"]
    if deletion:
        words = words[1:]
    if not words or words[-1] != "0" or (deletion and len(words) == 1):
        raise ValueError("Неверное окончание строки RUP")
    clause = []
    for token in words[:-1]:
        value = int(token)
        if not 0 < abs(value) <= top or str(value) != token:
            raise ValueError("Неверный литерал RUP")
        clause.append(value)
    return deletion, clause


def _check_rup(model, proof, stats=None):
    """Проверяет добавления распространением единичных литералов до получения противоречия.

    Удаления можно пропустить. Если отрицание очередного дизъюнкта
    противоречит подмножеству базы, то противоречит и полной базе.
    Здесь не вызываются solve() и сам решатель, создавший трассу.

    @param model Построенная булева модель задачи.
    @param proof Последовательность шагов вывода.
    @param stats Показатели вычислительного пакета.
    """
    learned = 0
    closed = False
    if stats is None:
        stats = {}
    stats["contradiction"] = False
    with Solver(name="m22", bootstrap_with=model.clauses) as checker:
        for i, line in enumerate(proof, 1):
            try:
                deletion, clause = _rup_line(line, model.top)
            except ValueError:
                stats["format_error_line"] = i
                return False, learned
            if deletion:
                continue
            if closed:
                stats["format_error_line"] = i
                return False, learned
            consistent, _ = checker.propagate(assumptions=[-x for x in clause])
            if consistent:
                stats["invalid_rup_line"] = i
                return False, learned
            learned += 1
            if not clause:
                closed = stats["contradiction"] = True
            else:
                checker.add_clause(clause)
    return closed, learned


def _check_witness(s, chords, external):
    """Независимо проверяет граф, извлечённый из удовлетворяющего присваивания.

    @param s Проверенная спецификация пороговой задачи.
    @param chords Хорды одной копии колеса.
    @param external Межслойные рёбра в сквозной нумерации.
    """
    n, w = s["n"], s["w"]
    cycle = [(i, (i + 1) % n) for i in range(n)]
    internal = cycle + chords

    def valid(size, edges, degree, bound):
        """Сверяет степени и расстояния с параметрами пороговой задачи."""
        graph = [set() for _ in range(size)]
        for i, j in edges:
            if i == j or j in graph[i]:
                return False
            graph[i].add(j)
            graph[j].add(i)
        if any(len(row) != degree for row in graph):
            return False
        for u in range(size):
            dist = [-1] * size
            dist[u] = 0
            todo = deque([u])
            while todo:
                i = todo.popleft()
                for j in graph[i]:
                    if dist[j] < 0:
                        dist[j] = dist[i] + 1
                        todo.append(j)
            if min(dist) < 0 or max(dist) > bound:
                return False
        return True

    if w == 1:
        return valid(n, internal, s["k"], s["target"])
    if not valid(n, internal, s["k"], n if s["h"] else s["cap"]):
        return False
    if any(u // n == v // n for u, v in external):
        return False
    edges = [(a * n + i, a * n + j) for a in range(w) for i, j in internal]
    return valid(n * w, edges + external, s["k"] + s["l"], s["target"])


def unique_fields(pairs):
    """Не допускает повторного задания одного поля в JSON-свидетельстве.

    @param pairs Пары имён и значений полей.
    """
    obj = dict(pairs)
    if len(obj) != len(pairs):
        raise ValueError("Повтор поля в доказательстве")
    return obj


def replay(artifact):
    """Восстанавливает запрос из артефакта и проверяет решение без доверия исходному запуску.

    Результат применим к указанным параметрам только при verified=True.

    @param artifact Двоичное свидетельство GRE-SAT1.
    """
    if not isinstance(artifact, bytes) or not artifact.startswith(b"GRE-SAT1\n"):
        raise ValueError("Неизвестный формат SAT-артефакта")
    try:
        reader = zlib.decompressobj()
        raw = reader.decompress(artifact[9:], _MAX_BYTES + 1)
        if len(raw) > _MAX_BYTES or not reader.eof or reader.unused_data:
            raise ValueError("Повреждённая или слишком большая SAT-запись")
        payload = json.loads(raw, object_pairs_hook=unique_fields)
        if not isinstance(payload, dict) or set(payload) != {
            "params",
            "status",
            "clauses",
            "assignment",
            "proof",
        }:
            raise ValueError("Неверный набор полей SAT-артефакта")
        spec = _check_spec(**payload["params"])
        model = _Model(spec)
        model.build()
        if model.clauses != payload["clauses"] or any(
            type(v) is not int for clause in payload["clauses"] for v in clause
        ):
            raise ValueError("Формула отличается от заново построенной")
        status = payload["status"]
        if not isinstance(payload["assignment"], list) or not isinstance(payload["proof"], list):
            raise ValueError("Неверный тип данных свидетельства SAT")
        stats = dict(kind=_kind(spec), variables=model.top, clauses=len(model.clauses))
        chords, external = [], []
        if status == "SAT":
            assignment = payload["assignment"]
            truth = set(assignment)
            verified = (
                not payload["proof"]
                and all(type(v) is int and 0 < abs(v) <= model.top for v in assignment)
                and len({abs(v) for v in truth}) == len(truth)
                and all(any(v in truth for v in c) for c in model.clauses)
            )
            if verified:
                chords, external = model.edges(truth)
                verified = _check_witness(spec, chords, external)
        elif status == "UNSAT":
            if payload["assignment"]:
                raise ValueError("В сертификате UNSAT присутствует присваивание")
            verified, stats["rup_steps"] = _check_rup(model, payload["proof"], stats)
        else:
            raise ValueError("Неизвестное заключение")
    except (zlib.error, KeyError, TypeError, AttributeError, _Budget) as exc:
        raise ValueError("Не удалось восстановить SAT-артефакт") from exc
    return dict(
        status=status if verified else "UNKNOWN",
        verified=verified,
        params=spec,
        chords=chords,
        external=external,
        stats=stats,
    )
