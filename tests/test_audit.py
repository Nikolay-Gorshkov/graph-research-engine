"""Сквозные регрессии математических границ, планировщика и каталога."""

import sqlite3
from collections import deque
from itertools import permutations

import pytest

from engine import _native, archive, codec, planner, rules, solver, verify


@pytest.fixture
def db():
    """Подготавливает изолированный реестр для проверки каталога."""
    conn = sqlite3.connect(":memory:")
    conn.row_factory = sqlite3.Row
    conn.execute("PRAGMA foreign_keys=ON")
    conn.executescript(archive.SCHEMA)
    try:
        yield conn
    finally:
        conn.close()


def start(db, **options):
    """Регистрирует тестовую сессию с заданными настройками.

    @param db Соединение SQLite с реестром.
    @param options Настройки запуска.
    """
    cfg = planner.validate_config(
        dict(n="6", k="3", w="2", l="1", strategy="catalog", engine="exact", batch=17) | options
    )
    sid = db.execute("INSERT INTO sessions(started,status) VALUES('test','running')").lastrowid
    grid = planner.Grid(cfg)
    cursor = 0
    while cursor < grid.size:
        cursor = grid.fill(db, sid, cursor, 30)
    return sid, cfg


def run(db, sid, cfg, max_steps=400):
    """Выполняет пакеты до завершения либо заданного предела.

    @param db Соединение SQLite с реестром.
    @param sid Номер вычислительной сессии.
    @param cfg Проверенные параметры сессии.
    @param max_steps Максимальное число пакетов.
    """
    for _ in range(max_steps):
        jobs = planner.select(db, sid, cfg, 50, 3)
        if not jobs:
            open_tasks = db.execute(
                """SELECT count(*) FROM scope s JOIN tasks t ON s.task=t.id
                                    WHERE s.session=? AND NOT t.complete""",
                (sid,),
            ).fetchone()[0]
            if not open_tasks:
                return
        assert len(jobs) == len({j["t"]["id"] for j in jobs})
        results = [solver.work(j) for j in jobs]
        with db:
            for job, result in zip(jobs, results):
                solver.commit(db, sid, job, result)
    raise AssertionError("Планировщик не закончил малый каталог")


def brute_catalog(n, h):
    """Перечисляет все перестановки и проверяет диаметры обычным поиском в ширину.

    @param n Число вершин в колесе.
    @param h Хорды фиксированного колеса в локальной нумерации.
    """
    inner = [(i, (i + 1) % n) for i in range(n)] + list(h)
    best = 2 * n
    winners = set()
    for perm in permutations(range(n)):
        if perm > tuple(perm.index(i) for i in range(n)):
            continue
        external = tuple((i, n + j) for i, j in enumerate(perm))
        graph = [set() for _ in range(2 * n)]
        for a, b in inner + [(i + n, j + n) for i, j in inner] + list(external):
            graph[a].add(b)
            graph[b].add(a)
        diameter = 0
        for start_at in range(2 * n):
            dist = {start_at: 0}
            todo = deque([start_at])
            while todo:
                u = todo.popleft()
                for v in graph[u]:
                    if v not in dist:
                        dist[v] = dist[u] + 1
                        todo.append(v)
            assert len(dist) == 2 * n
            diameter = max(diameter, max(dist.values()))
        if diameter < best:
            best, winners = diameter, set()
        if diameter == best:
            winners.add(external)
    return best, winners


@pytest.mark.parametrize("fixed_first", [False, True])
def test_parent_catalogs(db, fixed_first):
    """Сравнивает накопленные каталоги по основаниям с независимым перебором.

    @param db Соединение SQLite с реестром.
    @param fixed_first Порядок обработки фиксированного и свободного оснований.
    """
    if fixed_first:
        run(db, *start(db, stage="cylinder", fixed="0-3,1-4,2-5"))
    sid, cfg = start(db, nodes=127)
    run(db, sid, cfg)
    rows = [dict(t) for t in db.execute("SELECT * FROM tasks ORDER BY id")]
    assert len(rows) == 4 and all(t["proved"] and t["complete"] for t in rows)
    (wheel,) = [t for t in rows if t["kind"] == "P"]
    (global_task,) = [t for t in rows if t["kind"] == "Q"]
    assert (wheel["lb"], wheel["classes"]) == (2, "2")
    assert (global_task["lb"], global_task["classes"]) == (2, "21")
    assert not db.execute("SELECT 1 FROM checkpoints").fetchone()
    optimum_by_parent = {}
    for t in rows:
        if t["kind"] != "R":
            continue
        assert t["parent"] == global_task["id"]
        h, d = archive.wheel(db, t["ref"])
        best, expected = brute_catalog(6, h)
        assert d == 2 and t["lb"] == t["ub"] == best
        assert int(t["classes"]) == len(expected) == t["graphs"]
        got = {archive.graph(db, t["id"], i)["external"] for i in range(t["graphs"])}
        assert got == expected
        optimum_by_parent[h] = (best, got)
    assert sorted((d, len(es)) for d, es in optimum_by_parent.values()) == [(2, 21), (3, 398)]
    for i in range(21):
        g = archive.graph(db, global_task["id"], i)
        diameter, catalog = optimum_by_parent[g["chords"]]
        assert diameter == g["diameter"] == 2 and g["external"] in catalog
    with pytest.raises(ValueError):
        archive.graph(db, global_task["id"], 21)
    # Повторный запуск должен использовать уже готовые таблицы.
    previous = db.execute("SELECT count(*) FROM graphs").fetchone()[0]
    run(db, *start(db))
    assert db.execute("SELECT count(*) FROM graphs").fetchone()[0] == previous


def test_transfer_changes_coordinates_not_catalog(db):
    """Сверяет перенумерацию классов при переносе на изоморфное колесо.

    @param db Соединение SQLite с реестром.
    """
    n, k = 8, 4
    a = ((0, 2), (0, 4), (1, 3), (1, 6), (2, 5), (3, 7), (4, 6), (5, 7))
    b = ((0, 2), (0, 4), (1, 4), (1, 6), (2, 5), (3, 6), (3, 7), (5, 7))
    sid, cfg = start(db, n="8", k="4", batch=64)
    p = archive.ensure(db, sid, n, k)
    q = archive.ensure(db, sid, n, k, 2, 1, 0, p["id"])
    wheels = [solver.verified(n, k, 1, 0, h, ()) for h in (a, b)]
    archive.publish(db, sid, p, wheels, "test", 0, {})
    tasks = [archive.ensure(db, sid, n, k, 2, 1, archive.remember(db, n, k, h, 2), q["id"]) for h in (a, b)]
    first, second = tasks
    found = _native.exact(n, k, 2, 1, a, 2, 500, 300)
    assert found["done"] and len(found["solutions"]) == 16
    data = [solver.verified(n, k, 2, 1, a, ext, d) for d, ext in found["solutions"]]
    archive.publish(db, sid, first, data, "test", 0, {}, done=True)
    job = solver.prepare(db, sid, second, cfg, 20)
    assert job["key"] == "transfer"
    solver.commit(db, sid, job, solver.work(job))
    after = archive.task(db, second["id"])
    direct = _native.exact(n, k, 2, 1, b, 2, 500, 300)
    assert after["complete"] and direct["done"] and after["classes"] == "16"
    assert {archive.graph(db, second["id"], i)["external"] for i in range(16)} == {
        tuple(edges) for _, edges in direct["solutions"]
    }
    # Две разные H должны дать две разные части глобального каталога.
    q = archive.task(db, q["id"])
    assert q["classes"] == "32" and not q["complete"]
    assert {archive.graph(db, q["id"], i)["chords"] for i in range(32)} == {a, b}


def test_wrong_parent_rejected_even_for_valid_graph(db):
    """Проверяет отказ при допустимом графе с чужим основанием.

    @param db Соединение SQLite с реестром.
    """
    sid, _ = start(db)
    h = ((0, 3), (1, 4), (2, 5))
    other = ((0, 2), (1, 4), (3, 5))
    ref = archive.remember(db, 6, 3, h, 2)
    r = archive.ensure(db, sid, 6, 3, 2, 1, ref)
    d, external = _native.exact(6, 3, 2, 1, other, 2, 50, 1)["solutions"][0]
    valid_for_other = solver.verified(6, 3, 2, 1, other, external, d)
    assert d == 2 and verify.check(6, 3, 2, 1, h, external)["diameter"] == 3
    with pytest.raises(ValueError):
        archive.publish(db, sid, r, [valid_for_other], "test", 0, {})
    assert not archive.task(db, r["id"])["proved"]
    assert not db.execute("SELECT id FROM graphs WHERE task=?", (r["id"],)).fetchone()


def test_bounds_apply_only_to_their_domain():
    """Проверяет ограничения применимости нижних оценок."""
    h = codec.pairs((i, (i + 7) % 25) for i in range(25))
    assert verify.check(25, 4, 1, 0, h)["diameter"] == 3
    lb, cert = rules.bound(25, 4, 2, 4, cap=3, h=h)
    (energy,) = [entry for entry in cert if entry["id"] == "energy"]
    assert lb == 3 and energy["left"] == 5330 and energy["right"] == 5248
    adj = verify.rebuild(25, 4, 1, 0, h)
    far = [(i, j) for i in range(25) for j in range(i + 1, 25) if j not in adj[i] and not adj[i] & adj[j]]
    vector = energy["vector"]
    assert sum((vector[i] - vector[j]) ** 2 for i, j in far) == energy["left"]
    assert 4**2 * sum(x * x for x in vector) == energy["right"]
    assert rules.bound(25, 4, 2, 4, cap=3)[0] == 2
    assert rules.bound(25, 4, 2, 4, cap=3, h=h, disabled=("energy",))[0] == 2
    assert rules.bound(25, 4, 2, 5, cap=3, h=h)[0] == 2
    for k in (8, 9, 10, 11, 12, 16):
        for l in (2, 3, 4):
            assert rules.bound(4 * k + 6, k, 3, l, cap=2)[0] == 3
            # Проверяем саму оценку, выключив отдельный идентификатор семейства.
            assert rules.bound(4 * k + 6, k, 3, l, cap=2, disabled=("family",))[0] == 3


def test_implicit_all_small_and_random_access(db):
    """Сравнивает прямой доступ с полным перечислением на малых каталогах.

    @param db Соединение SQLite с реестром.
    """
    for n in range(4, 9):
        wanted = set()
        for perm in permutations(range(n)):
            inverse = tuple(perm.index(i) for i in range(n))
            wanted.add(min(perm, inverse))
        assert codec.implicit_count(n) == len(wanted)
        for i in range(len(wanted)):
            edges = codec.implicit_at(n, i)
            perm = tuple(v - n for _, v in edges)
            wanted.remove(perm)
            assert codec.implicit_rank(n, edges) == i
            assert codec.implicit_rank(n, [(v - n, n + u) for u, v in edges]) == i
        assert not wanted
    run(db, *start(db, n="16", k="15"))
    q = archive.one(db, "SELECT * FROM tasks WHERE kind='Q'")
    expected = 10_461_418_047_368
    assert q["complete"] and q["implicit"] and int(q["classes"]) == expected
    assert q["graphs"] == 1
    for index in (0, 1, 500, expected // 2, expected - 1):
        g = archive.graph(db, q["id"], index)
        assert verify.verify_record(g)["diameter"] == 2
        assert codec.implicit_rank(16, g["external"]) == index
    with pytest.raises(ValueError):
        archive.graph(db, q["id"], expected)


def test_checkpoint_and_graph_integrity(db):
    """Проверяет выявление изменений графа и контрольной точки.

    @param db Соединение SQLite с реестром.
    """
    sid, cfg = start(db, stage="wheel", nodes=1, n="10", k="4")
    for _ in range(2):
        (job,) = planner.select(db, sid, cfg, 50, 1)
        solver.commit(db, sid, job, solver.work(job))
    record_id = job["t"]["id"]
    state, _ = archive.checkpoint(db, record_id, "exact")
    assert state
    db.execute("UPDATE checkpoints SET state=? WHERE task=?", (state[:-1], record_id))
    with pytest.raises(ValueError):
        planner.select(db, sid, cfg, 50, 1)
    db.execute("UPDATE graphs SET checksum=X'01' WHERE task=?", (record_id,))
    with pytest.raises(ValueError):
        archive.graph(db, record_id)


@pytest.mark.parametrize(
    "problem,classes,labeled",
    [
        ((4, 3, 4, 1, [(0, 2), (1, 3)]), 15_619, 366_336),
        ((4, 3, 3, 7, [(0, 2), (1, 3)]), 292, 1_728),
        ((5, 4, 2, 2, [(0, 2), (0, 3), (1, 3), (1, 4), (2, 4)]), 1_076, 2_040),
        ((10, 4, 1, 0, []), 1_350, 23_687),
    ],
)
def test_orbit_sum_after_resume(problem, classes, labeled):
    """Сверяет число классов и сумму размеров орбит после продолжения.

    @param problem Набор параметров задачи для точного поиска.
    @param classes Ожидаемое число классов.
    @param labeled Число решений с различимыми метками.
    """
    n, _, w, _, _ = problem
    counter = _native.burnside(*problem)
    assert (counter["classes"], counter["labeled"]) == (classes, labeled)
    state = b""
    seen = set()
    total = 0
    for _ in range(500):
        result = _native.exact(*problem, n * w, 100, 177, state, {"all": True, "nodes": 1701})
        for d, e in result["solutions"]:
            assert d <= n * w and tuple(e) not in seen
            seen.add(tuple(e))
            info = _native.symmetry_info(n, w, e)
            assert info["canonical"] == e
            assert info["stabilizer"] * info["orbit"] == counter["group"]
            total += info["orbit"]
        if result["done"]:
            break
        state = result["state"]
    assert result["done"] and len(seen) == classes and total == labeled


def test_parallel_branch_archive_resume(db):
    """Проверяет восстановление отдельных ветвей параллельного поиска.

    @param db Соединение SQLite с реестром.
    """
    sid, cfg = start(db, stage="wheel", n="10", k="4", nodes=31, batch=13)
    # Сначала строится верхняя граница. После выдачи нескольких ветвей
    # уменьшаем число исполнителей до одного и затем меняем снова.
    widths = [1, 4, 1, 2, 1, 3]
    for turn in range(500):
        slots = widths[turn % len(widths)]
        jobs = solver.expand(db, planner.select(db, sid, cfg, 50, slots), slots)
        if not jobs:
            break
        if turn:
            assert len({j["anchor_length"] for j in jobs}) == len(jobs)
        outputs = [solver.work(job) for job in jobs]
        with db:
            for job, result in reversed(list(zip(jobs, outputs))):
                solver.commit(db, sid, job, result)
        current = archive.task(db, jobs[0]["t"]["id"])
        pending = db.execute("SELECT COUNT(*) FROM branches WHERE NOT done").fetchone()[0]
        if pending:
            assert not current["complete"]
    assert current["complete"] and current["classes"] == "624" and current["ub"] == 2
    assert {tuple(row) for row in db.execute("SELECT length, done FROM branches")} == {
        (2, 1),
        (3, 1),
        (4, 1),
        (5, 1),
    }
    assert not db.execute("SELECT 1 FROM checkpoints").fetchone()
    reference = _native.exact(10, 4, 1, 0, [], 2, 500, 1000)
    assert reference["done"]
    assert {tuple(h) for d, h in reference["solutions"]} == {
        archive.graph(db, current["id"], i)["chords"] for i in range(624)
    }
