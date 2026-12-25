"""Read-only evidence retrieval. No heuristic or model can establish truth."""

import hashlib
import json
import re
import unicodedata
from collections import Counter
from pathlib import Path

HERE = Path(__file__).resolve().parent
ROOT = HERE.parent
CACHE = Path.home() / "Library/Caches/science-ci-graph"
CITE = re.compile(r"\[@([^\]]+)\]|\\cite\w*\s*\{([^}]+)\}")
NUMBER = re.compile(r"(?<!\d)[−-]?\d+(?:[ \u00a0\u202f]\d{3})*(?:[.,]\d+)?")
FIELDS = re.compile(r"\{([a-zA-Z0-9_.]+)\}")


def digest(data):
    return hashlib.sha256(
        data if isinstance(data, bytes) else data.encode()
    ).hexdigest()


def encoded(obj):
    return json.dumps(
        obj, ensure_ascii=False, sort_keys=True, indent=2, allow_nan=False
    )


def read(path):
    return json.loads(Path(path).read_text(encoding="utf-8"))


def safe_input(path):
    path = Path(path).resolve()
    # No discovery, registration or checks of report trees.
    if path.is_relative_to(ROOT):
        part = (
            unicodedata.normalize("NFC", (path.relative_to(ROOT).parts or ("",))[0])
            .casefold()
            .replace("ё", "е")
        )
        if "отчет" in part or part in ("output", "архивы_и_выгрузки"):
            raise ValueError("Каталоги прежних отчётов исключены из Scientific CI")
    return path


def tokenize(s):
    return set(re.findall(r"[\w]{3,}", s.lower()))


def raw_numbers(s):
    # Parenthesized parameter vectors are not pairs of decimal fractions.
    s = re.sub(
        r"\(\s*[−-]?\d+(?:\s*,\s*[−-]?\d+){2,}\s*\)",
        lambda m: m.group().replace(",", "|"),
        s,
    )
    return [
        re.sub(r"\s", "", m.group()).replace(",", ".").replace("−", "-")
        for m in NUMBER.finditer(s)
    ]


def extract(text, name, policy):
    result = []
    repeat = Counter()
    fenced = False
    for no, raw in enumerate(text.splitlines(), 1):
        if raw.lstrip().startswith("```"):
            fenced = not fenced
            continue
        if fenced or raw.lstrip().startswith(
            (
                "# ",
                "##",
                "%",
                r"\label",
                r"\section",
                r"\subsection",
                r"\begin",
                r"\end",
            )
        ):
            continue
        masked = CITE.sub(lambda m: "x" * len(m.group()), raw)
        for m in re.finditer(r".+?(?:[.!?;](?=\s|$)|$)", masked):
            span = raw[m.start() : m.end()].strip()
            refs = [
                k.strip().lstrip("@")
                for parts in CITE.findall(span)
                for k in re.split("[,;]", parts[0] or parts[1])
            ]
            plain = (
                CITE.sub("", span).strip(" \t~.;").replace("**", "").replace(r"\,", " ")
            )
            plain = re.sub(r"^(?:[-*•]\s+|\\item\s+)", "", plain).strip()
            if not plain and not refs:
                continue
            key = digest(plain)[:12]
            repeat[key] += 1
            loc = f"{name}:{no}:{m.start() + len(m.group()) - len(m.group().lstrip()) + 1}"
            result.append(
                dict(
                    id=f"{key}-{repeat[key]}",
                    location=loc,
                    text=plain,
                    raw=span,
                    refs=refs,
                    critical=bool(re.search(policy["critical"], plain)),
                    numbers=raw_numbers(plain),
                )
            )
    if fenced:
        raise ValueError("Незакрытый блок кода")
    if not result:
        raise ValueError("Нет текстовых единиц для проверки")
    return result


def aggregate(rows):
    def stat(sub):
        def cell(r):
            return tuple(r[x] for x in "NKWL")

        return dict(
            cells=len({cell(r) for r in sub}),
            rows=len(sub),
            new=len({cell(r) for r in sub if r["new_cell"]}),
            vertices=max(r["N"] * r["W"] for r in sub),
            degree=max(r["L"] for r in sub),
        )

    if not all(r["finished"] and r["independently_verified"] for r in rows) or len(
        {r["task_id"] for r in rows}
    ) != len(rows):
        raise ValueError("Неполная либо дублированная серия")
    return {
        "all": stat(rows),
        "controls": stat([r for r in rows if r["category"] == "engine_control"]),
        "study": stat([r for r in rows if r["category"] == "confirmation"]),
    }


class Library:
    def __init__(self, catalog):
        self.sources = {}
        self.rules = []
        self.certificates = {}
        self.passages = []
        data = {}
        for key, item in catalog["sources"].items():
            if not re.fullmatch(r"[\w.-]+", key):
                raise ValueError("Недопустимый ключ источника")
            path = safe_input(ROOT / item["path"])
            record = self.sources[key] = {**item, "available": False}
            try:
                content = path.read_bytes()
                record["observed"] = digest(content)
                if record["observed"] != item["sha256"]:
                    record["error"] = "Контрольная сумма отличается"
                    continue
                text = content.decode("utf-8")
                if path.suffix == ".json":
                    d = json.loads(text)
                    data[key] = aggregate(d["results"]) if key == "round" else d
                else:
                    for i, line in enumerate(text.splitlines(), 1):
                        if line.strip():
                            self.passages.append((key, str(i), line.strip()))
                record["available"] = True
            except (OSError, ValueError) as exc:
                record["error"] = str(exc)
        for key in catalog.get("round_certificates", []):
            if not self.sources[key]["available"]:
                continue
            from verify_round import audit

            report = data[key]
            try:
                current = audit()
            except (OSError, ValueError, KeyError) as error:
                self.sources[key].update(available=False, error=str(error))
                continue
            if (
                encoded(current) != encoded(report)
                or not current["supported_by_registered_metadata"]
            ):
                self.sources[key].update(
                    available=False, error="Повторный расчёт расходится с протоколом"
                )
                continue
            self.certificates[report["claim"].rstrip(".")] = (
                key,
                self.sources[key]["path"]
                + " · plan.json и results_compact.json · "
                + str(report["research_cells"])
                + " точек, несовпадений диаметров — 0. Точек с недоказанной оптимальностью хотя бы одной ступицы — "
                + str(len(report["cells_with_unproven_parent"])),
            )
        for key, template in catalog["rules"]:
            fields = FIELDS.findall(template)
            if not fields or key not in self.sources:
                raise ValueError(template)
            # Only entire controlled clauses match, including domain and polarity.
            pattern = r"([0-9]+(?:[ \u00a0\u202f][0-9]{3})*)".join(
                re.escape(x) for x in re.split(r"\{[a-zA-Z0-9_.]+\}", template)
            )
            values = []
            if self.sources[key]["available"]:
                for field in fields:
                    value = data[key]
                    for step in field.split("."):
                        value = value[step]
                    if type(value) is not int:
                        raise ValueError(field)
                    values.append(value)
                quote = FIELDS.sub(lambda m: str(values[fields.index(m[1])]), template)
                self.passages.append((key, ", ".join(fields), quote))
            self.rules.append((key, re.compile(pattern, re.I), fields, values))

    def search(self, claim, k):
        query = tokenize(claim["text"])

        def rank(p):
            words = tokenize(p[2])
            return (
                p[0] in claim["refs"],
                len(query & words) / max(1, len(query | words)),
            )

        items = sorted(
            (p for p in self.passages if rank(p)[1] > 0), key=rank, reverse=True
        )[:k]
        return [
            dict(key=key, locator=field, quote=quote) for key, field, quote in items
        ]

    def check(self, c, k):
        c.update(
            status="unverified",
            evidence="Подтверждение не найдено",
            checks=[],
            support=[],
            candidates=self.search(c, k),
            method="pending",
        )
        c["missing"] = [
            key for key in c["refs"] if not self.sources.get(key, {}).get("available")
        ]
        for key, regex, fields, values in self.rules:
            match = regex.fullmatch(c["text"])
            if not match:
                continue
            if not values:
                c["missing"].append(key)
                continue
            for field, actual, expected in zip(fields, match.groups(), values):
                actual = int(re.sub(r"\s", "", actual))
                c["checks"].append(
                    dict(key=key, field=field, actual=actual, expected=expected)
                )
            passages = [
                p for p in self.passages if p[0] == key and p[1] == ", ".join(fields)
            ]
            c["constants"] = len(c["numbers"]) - len(fields)
            c["method"] = "deterministic"
            c["evidence"] = (
                f"{self.sources[key]['path']} · {passages[0][1]} → {passages[0][2]}"
            )
            c["status"] = (
                "supported"
                if all(x["actual"] == x["expected"] for x in c["checks"])
                else "contradicted"
            )
            if c["status"] == "supported":
                c["support"].append(key)
        if c["text"] in self.certificates and c["status"] == "unverified":
            cert, proof = self.certificates[c["text"]]
            c.update(
                status="supported", method="recomputed", support=[cert], evidence=proof
            )
        if c["missing"] and c["status"] == "unverified":
            c.update(
                status="unavailable",
                evidence="Нет проверяемого источника " + ", ".join(c["missing"]),
            )
        return c


def guards(before, after, policy, issue):
    """Strict edit invariants, independently of grades or semantic model."""
    from difflib import SequenceMatcher

    a = [c["text"] for c in before]
    b = [c["text"] for c in after]
    align = {}
    for tag, i, j, k, l in SequenceMatcher(None, a, b, autojunk=False).get_opcodes():
        if tag == "insert":
            continue
        for idx, old in enumerate(before[i:j]):
            new = after[k + idx] if idx < l - k else None
            if new is None:
                issue(
                    "critical",
                    "removed",
                    old["location"],
                    "Утрата исходной единицы",
                    old["text"],
                    "Вернуть факт и проверить его связь с выводом.",
                )
                continue
            align[old["id"]] = new["id"]
            for code, title, f in [
                (
                    "numeric_change",
                    "Изменились значения или порядок чисел",
                    lambda c: c["numbers"],
                ),
                (
                    "qualification",
                    "Изменились ограничения или отрицания",
                    lambda c: re.findall(policy["qualifiers"], c["text"].lower()),
                ),
                (
                    "citation_loss",
                    "Утрачена опора на источник",
                    lambda c: Counter(c["refs"]),
                ),
            ]:
                bad = (
                    bool(f(old) - f(new))
                    if code == "citation_loss"
                    else f(old) != f(new)
                )
                if bad:
                    issue(
                        "critical",
                        code,
                        new["location"],
                        title,
                        old["raw"] + " → " + new["raw"],
                        "Восстановить исходные условия, числа и источники.",
                    )
            if old["critical"]:
                new["critical"] = True
            if old["status"] == "supported" and new["status"] != "supported":
                issue(
                    "critical",
                    "support_loss",
                    new["location"],
                    "Утрачено подтверждение",
                    old["evidence"],
                    "Подтвердить новую формулировку по тому же источнику.",
                )
    return align
