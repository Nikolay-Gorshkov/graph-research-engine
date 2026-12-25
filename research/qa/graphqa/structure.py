"""Independent structural checks. Reuse the existing ordinary BFS only in an isolated build."""

from collections import Counter, deque
import json
import subprocess
import ctypes
from hashlib import sha256
from pathlib import Path
import platform
from common import CFG, PROGRAM, ARCHIVE, BLOCK, ROOT, calc, issue, load

VERIFY = PROGRAM / "research_night_v3/verify.cpp"


def build_verify(work):
    target = work / ("bfs.dylib" if platform.system() == "Darwin" else "bfs.so")
    if platform.system() == "Darwin":
        cmd = ["xcrun", "clang++", "-std=c++17", "-O3", "-dynamiclib"]
    else:
        cmd = ["c++", "-std=c++17", "-O3", "-fPIC", "-shared"]
    subprocess.run(
        [*cmd, str(VERIFY), "-o", str(target)],
        check=True,
        timeout=90,
        capture_output=True,
    )
    dll = ctypes.CDLL(str(target))
    i32, i64 = ctypes.c_int32, ctypes.c_int64
    func = dll.verify_score
    func.argtypes = [
        ctypes.c_int,
        ctypes.c_int,
        ctypes.POINTER(i32),
        ctypes.POINTER(i64),
    ]
    func.restype = ctypes.c_int

    def score(v, edges):
        out = (i64 * 3)()
        packed = (i32 * (2 * len(edges)))(*(x for uv in edges for x in uv))
        if func(v, len(edges), packed, out):
            raise ValueError("Неверное ребро для BFS")
        return list(out)

    return score


def python_bfs(v, edges):
    adj = [[] for _ in range(v)]
    for a, b in edges:
        adj[a].append(b)
        adj[b].append(a)
    counts = Counter()
    for i in range(v):
        q = deque([i])
        dist = [-1] * v
        dist[i] = 0
        while q:
            a = q.popleft()
            for b in adj[a]:
                if dist[b] < 0:
                    dist[b] = dist[a] + 1
                    q.append(b)
        counts.update(dist[i + 1 :])
    if -1 in counts:
        raise ValueError("Граф несвязен")
    return [max(counts), counts[max(counts)], sum(x * y for x, y in counts.items())]


def moore(v, d):
    capacity, h, layer = 1, 0, d
    while capacity < v:
        capacity += layer
        h += 1
        layer *= d - 1
    return h


def validate_score(v, d, score):
    if len(score) != 3 or any(type(x) is not int for x in score):
        raise ValueError("Неверный формат Φ")
    D, q, T = score
    pairs = v * (v - 1) // 2
    E = v * d // 2
    if not moore(v, d) <= D < v or not 1 <= q <= pairs or not pairs <= T <= pairs * D:
        raise ValueError(f"Связность или границы Φ · {score}")
    if D == 1 and (E != pairs or q != pairs or T != pairs):
        raise ValueError("D=1 требует полного графа")
    if D == 2 and (q != pairs - E or T != calc("sum_D2", pairs=pairs, edges=E)):
        raise ValueError("Нарушено тождество D=2")
    if D == 3 and T != calc("sum_D3", pairs=pairs, edges=E, q=q):
        raise ValueError("Нарушено тождество D=3")


def edge_set(edges, v):
    out = set()
    for i, pair in enumerate(edges):
        if not isinstance(pair, (list, tuple)) or len(pair) != 2:
            raise ValueError(f"edges[{i}] · ожидается пара")
        a, b = pair
        if (
            type(a) is not int
            or type(b) is not int
            or not (0 <= a < v and 0 <= b < v and a != b)
        ):
            raise ValueError(f"edges[{i}] · петля или выход за диапазон · {pair}")
        uv = (a, b) if a < b else (b, a)
        if uv in out:
            raise ValueError(f"edges[{i}] · повтор {uv}")
        out.add(uv)
    return out


def check_graph(params, edges, *, parent=None, expected=None, score=python_bfs):
    """Parent is the frozen labelled hub for II and frozen cylinder for III."""
    n, k, w, l, c, m = (
        params.get(a, default) for a, default in zip("NKWLCM", (None, None, 1, 0, 1, 0))
    )
    if any(type(x) is not int for x in (n, k, w, l, c, m)):
        raise ValueError("Параметры должны быть целыми")
    v = n * w * c
    d = k + l + m
    if not (
        n >= 3
        and 2 <= k < n
        and n * k % 2 == 0
        and w >= 1
        and c >= 1
        and v <= CFG["order_limit"]
    ):
        raise ValueError("Параметры кольца, чётность NK или размер вне диапазона")
    if (
        (w == 1 and (l or c != 1))
        or (w > 1 and not 1 <= l <= n * (w - 1))
        or n * w * l % 2
    ):
        raise ValueError("Недопустимые W,L или нечётное NWL")
    if (c == 1 and m) or (c > 1 and not 1 <= m <= n * w * (c - 1)) or v * m % 2:
        raise ValueError("Недопустимые C,M или нечётное NWCM")
    if (
        calc("order", N=n, W=w, C=c) != v
        or calc("degree", K=k, L=l, M=m) != d
        or calc("edges", v=v, d=d) != v * d // 2
        or calc("pairs", v=v) != v * (v - 1) // 2
    ):
        raise ValueError(
            "Формулы числа вершин, степени, рёбер или пар расходятся с моделью"
        )
    graph = edge_set(edges, v)
    if len(graph) != v * d // 2:
        raise ValueError(f"|E|={len(graph)} вместо {v * d // 2}")
    size = n * w if c > 1 else n
    frozen = {e for e in graph if e[1] < size}
    if parent is not None and frozen != edge_set(parent, size):
        raise ValueError("Изменён размеченный родитель")
    if c > 1:
        check_graph(dict(N=n, K=k, W=w, L=l), list(frozen), score=score)
    else:
        if (
            any((i, i + 1) not in frozen for i in range(n - 1))
            or (0, n - 1) not in frozen
        ):
            raise ValueError("Утрачено ребро выделенного кольца")
    outer = m if c > 1 else l
    inner_degree = [0] * v
    outer_degree = [0] * v
    for a, b in graph:
        if a // size == b // size:
            if (a % size, b % size) not in frozen:
                raise ValueError(f"Не совпадает копия родителя · {(a, b)}")
            inner_degree[a] += 1
            inner_degree[b] += 1
        else:
            outer_degree[a] += 1
            outer_degree[b] += 1
    if inner_degree != [d - outer] * v or outer_degree != [outer] * v:
        u = next(
            i
            for i in range(v)
            if (inner_degree[i], outer_degree[i]) != (d - outer, outer)
        )
        raise ValueError(
            f"Степени вершины {u} · {(inner_degree[u], outer_degree[u])} вместо {(d - outer, outer)}"
        )
    result = score(v, edges)
    validate_score(v, d, result)
    if expected is not None and (
        not isinstance(expected, (tuple, list))
        or any(type(x) is not int for x in expected)
        or list(expected) != result
    ):
        raise ValueError(f"Φ записано {expected}, BFS даёт {result}")
    return dict(order=v, degree=d, edges=len(graph), score=result, moore=moore(v, d))


def iter_results(path):
    # Stream each result object without holding the entire ~370 MiB JSON in memory.
    decoder = json.JSONDecoder()
    with path.open(encoding="utf-8") as stream:
        buf = stream.read(1 << 20)
        header, sep, buf = buf.partition('"results":[')
        if not sep:
            raise ValueError("Не найден массив results")
        yield json.loads(header + '"results":[]}')
        pos = 0
        while True:
            if len(buf) - pos < (1 << 18):
                buf = buf[pos:] + stream.read(1 << 20)
                pos = 0
            while pos < len(buf) and buf[pos].isspace():
                pos += 1
            if buf[pos : pos + 1] == "]":
                if (buf[pos + 1 :] + stream.read()).strip() != "}":
                    raise ValueError("Повреждён конец snapshot")
                return
            if pos >= len(buf):
                raise ValueError("Незавершённая запись")
            while True:
                try:
                    row, pos = decoder.raw_decode(buf, pos)
                    break
                except json.JSONDecodeError:
                    data = stream.read(1 << 20)
                    if not data or len(buf) - pos > (16 << 20):
                        raise
                    buf = buf[pos:] + data
                    pos = 0
            yield row
            if pos == len(buf):
                buf = stream.read(1 << 20)
                pos = 0
            if buf[pos : pos + 1] == ",":
                pos += 1
            elif buf[pos : pos + 1] not in ("]", ""):
                raise ValueError("Ожидается разделитель")


def audit_archive(work, limit=None):
    plan = load(ARCHIVE / "plan.json")
    compact = load(ARCHIVE / "results_compact.json")["results"]
    tasks = {r["id"]: r for r in plan["tasks"]}
    if len(tasks) != len(plan["tasks"]) or len({r["task_id"] for r in compact}) != len(
        compact
    ):
        raise ValueError("Дублирование идентификаторов в плане или сводке")
    compact = {r["task_id"]: r for r in compact}
    it = iter_results(ARCHIVE / "snapshot.json")
    header = next(it)
    errors = []
    verified = []
    seen = set()
    diam = Counter()
    bad = 0
    if (
        header["count"] != len(tasks)
        or header["plan_id"] != plan["plan_id"]
        or compact.keys() != tasks.keys()
    ):
        raise ValueError("Идентификатор или состав раунда расходится")
    bfs = build_verify(work)
    parents = plan["parents"]
    parent_checks = 0
    for pid, r in parents.items():
        try:
            a = check_graph(r, r["edges"], expected=r["score"], score=bfs)
            if a["score"][0] != r["diameter"]:
                raise ValueError("Диаметр ступицы")
            parent_checks += 1
        except ValueError as exc:
            errors.append(
                issue(
                    "parent",
                    f"plan.json · parents/{pid}",
                    "Нарушение модели ступицы",
                    exc,
                    "Сверить кольцо, степень, нумерацию и оценку.",
                )
            )
    for i, r in enumerate(it):
        if limit and i >= limit:
            break
        tid = r["task_id"]
        loc = f"snapshot.json · results[{i}] / {tid}"
        try:
            if tid in seen or tid not in tasks:
                raise ValueError("Повторная или незарегистрированная задача")
            seen.add(tid)
            t = tasks[tid]
            s = compact[tid]
            for k in (
                "N",
                "K",
                "W",
                "L",
                "seed",
                "parent_id",
                "budget_seconds",
                "category",
            ):
                if r[k] != t[k] or r[k] != s[k]:
                    raise ValueError(f"{k} не соответствует плану или сводке")
            if (
                s["score"] != r["score"]
                or s["diameter"] != r["diameter"]
                or s["lower_bound"] != r["lower_bound"]
            ):
                raise ValueError("В снимке и сводке разные результаты")
            parent = parents[t["parent_id"]]
            if (parent["N"], parent["K"]) != (t["N"], t["K"]):
                raise ValueError("Параметры ступицы не совпадают с задачей")
            result = check_graph(
                t, r["edges"], parent=parent["edges"], expected=r["score"], score=bfs
            )
            D = result["score"][0]
            lb = r["lower_bound"]
            if (
                r["diameter"] != D
                or not result["moore"] <= lb <= D
                or (r["proven"] and lb != D)
            ):
                raise ValueError(
                    f"Несовместимы диаметр, статус и границы · D={D}, LB={lb}"
                )
            diam[D] += 1
            verified.append(
                [
                    tid,
                    result["score"],
                    result["moore"],
                    lb,
                    sha256(
                        json.dumps(r["edges"], separators=(",", ":")).encode()
                    ).hexdigest(),
                ]
            )
        except (KeyError, TypeError, ValueError) as exc:
            bad += 1
            errors.append(
                issue(
                    "witness",
                    loc,
                    "Свидетель или его протокол не прошёл проверку",
                    exc,
                    "Сверить задачу, копии родителя и список рёбер. Повторить BFS.",
                )
            )
    if not limit and seen != tasks.keys():
        raise ValueError("Неполный снимок")
    return dict(
        tested=len(verified) + bad,
        valid=len(verified),
        invalid=bad,
        expected=len(tasks),
        feasibility=calc(
            "feasibility", feasible=len(verified), tested=len(verified) + bad
        )
        if verified or bad
        else None,
        diameters=dict(diam),
        parents=parent_checks,
        expected_parents=len(parents),
        moore_tight=sum(x[1][0] == x[2] for x in verified),
        columns=["task_id", "Phi", "Moore", "reported_lower", "ordered_edges_sha256"],
        rows=verified,
        issues=errors,
        inputs=[
            str(x.relative_to(ROOT))
            for x in (
                ARCHIVE / "plan.json",
                ARCHIVE / "snapshot.json",
                ARCHIVE / "results_compact.json",
                VERIFY,
            )
        ],
    )
