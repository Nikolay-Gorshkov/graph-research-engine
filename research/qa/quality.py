"""Review intake, graph reachability, parameterized measurement and gates."""

import ast
import operator
import re
from collections import Counter
from statistics import mean
from evidence import digest, encoded

OPS = {
    ast.Mult: operator.mul,
    ast.Div: operator.truediv,
    ast.Add: operator.add,
    ast.Sub: operator.sub,
}
PASS = {">=": operator.ge, "=": operator.eq, "<=": operator.le}


def formula(s, **values):
    def visit(n):
        if isinstance(n, ast.Name):
            return values[n.id]
        if isinstance(n, ast.Constant) and type(n.value) in (float, int):
            return n.value
        if isinstance(n, ast.BinOp) and type(n.op) in OPS:
            return OPS[type(n.op)](visit(n.left), visit(n.right))
        raise ValueError("Недопустимая формула")

    return visit(ast.parse(s, mode="eval").body)


def template(r, policy):
    from terminology import term_template

    return dict(
        terminology=term_template(r),
        binding=r["binding"],
        reviewer="",
        excluded_checked=False,
        terms_checked=False,
        complete=False,
        references_checked=False,
        fabricated={},
        nli_resolutions={
            digest(encoded(x)): "" for x in r.get("nli", []) if x.get("alert")
        },
        semantic={},
        claims={
            c["id"]: dict(
                critical=c["critical"],
                conclusion=False,
                goals=[],
                premises=[],
                citation_required=True,
                decision="",
                reason="",
                fix="",
                evidence=[],
            )
            for c in r["claims"]
        },
        llm=dict(
            model="",
            judge="",
            protocol="",
            ratings={
                k: dict(
                    votes={a: [] for a in rub["criteria"]}, claim="", reason="", fix=""
                )
                for k, rub in policy["rubrics"].items()
            },
        ),
    )


def required(value, msg):
    if not value:
        raise ValueError(msg)


def review_claims(r, review, lib, issue, hold):
    claims = {c["id"]: c for c in r["claims"]}
    if review:
        required(
            review["binding"] == r["binding"],
            "Рецензия относится к другому тексту, базе или конфигурации",
        )
        required(set(review["claims"]) == set(claims), "Не совпали единицы проверки")
    expert = review.get("reviewer", "").strip()
    if expert:
        required(
            expert.casefold() != r["author"].casefold(), "Оценщик совпадает с автором"
        )
        r["reviewer"] = expert
    if not expert or review.get("complete") is not True:
        hold.append("Нет полной независимой экспертной проверки")
    for cid, c in claims.items():
        row = review["claims"][cid] if expert else {}
        if row:
            required(
                all(
                    type(row.get(k)) is bool
                    for k in ("critical", "citation_required", "conclusion")
                ),
                "Нужны логические значения признаков",
            )
            required(
                all(
                    isinstance(row[k], list) and len(row[k]) == len(set(row[k]))
                    for k in ("goals", "premises")
                ),
                "Проверьте посылки и цели",
            )
        c.update(
            conclusion=row.get("conclusion", False),
            premises=row.get("premises", []),
            goals=row.get("goals", []),
            required=row.get("citation_required", True),
        )
        required(
            set(c["goals"]) <= set(r["objectives"])
            and set(c["premises"]) <= claims.keys(),
            "Ссылка вне графа",
        )
        c["critical"] = bool(c["critical"] or row.get("critical") or c["conclusion"])
        decision = row.get("decision")
        if decision:
            required(
                decision in ("supported", "contradicted")
                and row["reason"].strip()
                and row["evidence"],
                "Нет обоснования",
            )
            required(
                c["status"] not in {"supported", "contradicted"}
                or decision == c["status"],
                "Экспертный ответ конфликтует с проверкой",
            )
            keys = []
            notes = []
            for e in row["evidence"]:
                key = e["key"]
                required(
                    e["quote"].strip()
                    and any(
                        key == k and str(e["locator"]) == loc and e["quote"] in quote
                        for k, loc, quote in lib.passages
                    ),
                    "Не удалось воспроизвести цитату",
                )
                required(
                    e["relation"] in ("sufficient", "necessary"),
                    "Укажите достаточность либо необходимость",
                )
                if e["relation"] == "necessary":
                    required(
                        len(row["evidence"]) > 1 and e.get("without", "").strip(),
                        "Нет проверки без ссылки",
                    )
                notes.append(f"{key} · {e['locator']} · {e['quote']}")
                keys.append(key)
            required(len(set(keys)) == len(keys), "Повтор источника")
            c.update(
                status=decision,
                method="expert",
                evidence=" | ".join(notes) + " · " + row["reason"],
                support=keys if decision == "supported" else [],
                review_sources=keys,
                sufficient=[
                    e["key"] for e in row["evidence"] if e["relation"] == "sufficient"
                ],
            )
        if len(set(c["refs"])) != len(c["refs"]):
            issue(
                "critical",
                "duplicate",
                c["location"],
                "Повтор ключа в одном тезисе",
                c["raw"],
                "Оставить одну проверяемую запись на источник.",
            )
        for ref in c["missing"]:
            record = lib.sources.get(ref, {})
            reason = record.get("error", "Ключ отсутствует в реестре")
            issue(
                "critical",
                "unavailable",
                c["location"],
                "Источник недоступен или не идентифицирован",
                ref + " · " + reason,
                "Уточнить ключ, путь и контрольную сумму. Не считать запись вымышленной без проверки.",
            )
        if c["status"] == "contradicted":
            issue(
                "critical",
                "contradiction",
                c["location"],
                "Утверждение противоречит данным",
                c["raw"] + " ↔ " + c["evidence"],
                row.get("fix")
                or "Сверить значения и условия с указанными полями протокола.",
            )
        if c["status"] in ("unverified", "unavailable"):
            issue(
                "critical" if c["critical"] else "warning",
                "unsupported",
                c["location"],
                "Недостаточно доказательств",
                c["raw"] + " · " + c["evidence"],
                "Выделить атомарный тезис и приложить проверяемый фрагмент первоисточника.",
            )
        if c["required"] and not c["refs"]:
            issue(
                "warning",
                "uncited",
                c["location"],
                "Нет явной ссылки",
                c["raw"],
                "Указать источник рядом с тезисом после проверки содержания.",
            )
        adequate = set(c.get("sufficient", c["support"])) & set(c["refs"])
        if c["support"] and set(c["support"]) <= set(c["refs"]):
            adequate = set(c["support"])
        c["useful"] = sorted(adequate) if c["status"] == "supported" else []
        adequate = set(c["useful"])
        bad = set(c["refs"]) - adequate - set(c["missing"])
        if bad:
            issue(
                "warning",
                "citation",
                c["location"],
                "Поддержка тезиса ссылкой не установлена",
                ", ".join(sorted(bad)) + " · " + c["evidence"],
                "Проверить содержание и необходимость каждой ссылки.",
            )
    if expert:
        for key, proof in review.get("fabricated", {}).items():
            matches = [c for c in claims.values() if key in c["refs"]]
            required(
                matches and proof.strip(),
                "Нет основания для вывода о вымышленном источнике",
            )
            issue(
                "critical",
                "fabricated",
                matches[0]["location"],
                "Эксперт подтвердил вымышленную запись",
                key + " · " + proof,
                "Найти первоисточник и повторить проверку.",
            )


def ratings(review, policy, r, issue, hold):
    out = {}
    llm = review.get("llm", {})
    by_id = {c["id"]: c for c in r["claims"]}
    if not llm.get("model"):
        hold.append("Нет независимых оценок по рубрикам")
        r["tools"]["G-Eval · адаптация"] = "Нет голосов модели"
        return out
    required(
        llm["judge"].strip()
        and llm["judge"].strip().casefold() != r["author"].casefold()
        and llm["protocol"].strip(),
        "Нужен отдельный оценщик и протокол",
    )
    for k, rub in policy["rubrics"].items():
        row = llm["ratings"][k]
        scores = []
        weights = []
        for sub, w in rub["criteria"].items():
            votes = row["votes"][sub]
            required(
                w > 0
                and len(votes) >= policy["minimum_llm_votes"]
                and all(type(v) is int and 1 <= v <= 5 for v in votes),
                "Проверьте голоса по рубрике " + sub,
            )
            scores.append(w * mean(votes))
            weights.append(w)
        out[k] = formula(
            policy["rating_formula"], weighted_sum=sum(scores), weight_sum=sum(weights)
        )
        required(
            row["reason"].strip() and row["claim"] in by_id,
            "Нет привязки оценки к тексту",
        )
        target = next(m[5] for m in policy["metrics"] if m[6] == k)
        if out[k] < target:
            c = by_id[row["claim"]]
            required(row["fix"].strip(), "Нужна рекомендация для низкой оценки")
            issue(
                "warning",
                "llm_" + k,
                c["location"],
                row["reason"],
                c["raw"],
                row["fix"],
            )
    r["tools"]["G-Eval · адаптация"] = llm["model"] + " · " + llm["protocol"]
    return out


def trace(r, issue):
    by_id = {c["id"]: c for c in r["claims"]}
    memo = {}

    def reach(cid, path):
        if cid in memo:
            return memo[cid]
        c = by_id[cid]
        if cid in path or c["status"] != "supported" or not c["support"]:
            return False
        if c["conclusion"] and not c["premises"]:
            return False
        memo[cid] = all(reach(p, path | {cid}) for p in c["premises"])
        return memo[cid]

    goals = set()
    conclusions = traced = 0
    for c in by_id.values():
        if c["conclusion"]:
            conclusions += 1
            if reach(c["id"], set()):
                traced += 1
                goals.update(c["goals"])
            else:
                issue(
                    "critical",
                    "trace",
                    c["location"],
                    "У вывода нет непрерывной цепочки оснований",
                    c["raw"],
                    "Связать с проверенными посылками, исключить круговое обоснование.",
                )
    return dict(
        conclusions=conclusions,
        traced=traced,
        objectives=len(r["objectives"]),
        covered=len(goals),
    )


def measure(r, policy, review, base, issue, hold):
    claims = r["claims"]
    counts = Counter(c["status"] for c in claims)
    n = len(claims)
    checked = counts["supported"] + counts["contradicted"]
    r["coverage"] = dict(
        total=n,
        checked=checked,
        supported=counts["supported"],
        unverified=counts["unverified"],
        unavailable=counts["unavailable"],
    )
    expert = bool(r.get("reviewer"))
    if any(o["status"] != "approved" for o in r["terminology"]["occurrences"]) and not (
        expert and review.get("terms_checked") is True
    ):
        hold.append("Неутверждённым терминам нужна контекстная сверка экспертом")
    if checked < n:
        hold.append("Остались непроверенные утверждения или недоступные источники")
    signals = [x for x in r.get("nli", []) if x.get("alert")]
    for x in signals:
        resolution = (
            review.get("nli_resolutions", {}).get(digest(encoded(x)), "")
            if expert
            else ""
        )
        if not resolution.strip():
            hold.append("Ожидается решение эксперта по сигналу NLI")
    refs = [key for c in claims for key in c["refs"]]
    if refs and not (expert and review.get("references_checked") is True):
        hold.append("Требуется экспертная сверка библиографии")
    checks = [x for c in claims for x in c["checks"]]
    numbers = sum(len(c["numbers"]) for c in claims)
    tested = len(checks)
    constants = sum(c.get("constants", 0) for c in claims)
    if any(
        len(c["checks"]) + c.get("constants", 0) < len(c["numbers"]) for c in claims
    ):
        hold.append("Часть чисел не сверена с полями данных")
    approved = [
        x
        for x in r["terminology"]["occurrences"]
        if x["status"] == "approved" and not x["ambiguous"]
    ]
    terms = len(approved)
    preferred = sum(x["kind"] in ("preferred", "allowed") for x in approved)
    for c in claims:
        for good, bad in policy["glossary"]:
            errors = re.findall(r"\b(?:" + bad + r")\b", c["text"], re.I)

            if errors:
                issue(
                    "warning",
                    "term",
                    c["location"],
                    "Ненормативная форма термина",
                    ", ".join(errors),
                    "Сверить с глоссарием и сохранить обозначение.",
                )
    r["tools"]["Числа"] = (
        f"{tested} из {numbers - constants} значений сверено с полями. Констант в шаблонах — {constants}"
    )
    s = dict(
        total=n,
        supported=counts["supported"],
        evidenced=checked,
        valid=sum(r["sources"].get(x, {}).get("available", False) for x in refs),
        citations=len(refs),
        useful=sum(len(c["useful"]) for c in claims),
        cited=sum(bool(c["useful"]) and c["required"] for c in claims),
        needs_citation=sum(c["required"] for c in claims),
        conflicts=counts["contradicted"] if checked else None,
        unsupported=sum(c["critical"] and c["status"] != "supported" for c in claims),
        terms=terms,
        preferred=preferred,
        correct_numbers=sum(x["actual"] == x["expected"] for x in checks),
        tested_numbers=tested,
        original=0,
        preserved=None,
        fabricated=len(review.get("fabricated", {}))
        if refs and expert and review.get("references_checked") is True
        else None,
    )
    s.update(trace(r, issue))
    if not s["objectives"] or not s["conclusions"]:
        hold.append("Нужны зафиксированные задачи и размеченные выводы для приёмки")
    if base:
        s["original"] = len(base["claims"])
        preserved = 0
        incomplete = False
        for old in base["claims"]:
            cid = old["id"]
            target = r["align"].get(cid)
            if target == cid:
                preserved += 1
            elif target:
                answer = review.get("semantic", {}).get(cid, {}) if expert else {}
                if (
                    answer.get("new") == target
                    and answer.get("reason", "").strip()
                    and type(answer.get("equivalent")) is bool
                ):
                    if answer["equivalent"]:
                        preserved += 1
                    else:
                        issue(
                            "critical",
                            "meaning",
                            old["location"],
                            "Эксперт отметил изменение смысла",
                            answer["reason"],
                            "Вернуть исходный тезис и его ограничения.",
                        )
                else:
                    incomplete = True
                    issue(
                        "warning",
                        "meaning_pending",
                        old["location"],
                        "Эквивалентность не проверена",
                        old["raw"],
                        "Сопоставить с " + target + " в обоих направлениях.",
                    )
        if incomplete:
            hold.append("Не проверено сохранение смысла правок")
        else:
            s["preserved"] = preserved
    s.update(ratings(review, policy, r, issue, hold))
    r["counters"] = s
    r["metrics"] = []
    previous = {m["id"]: m["value"] for m in base["metrics"]} if base else {}
    for key, label, group, unit, op, target, num, den, note in policy["metrics"]:
        a, b = s.get(num), s.get(den)
        val = (
            None
            if a is None or den and not b
            else formula(policy["formulas"][unit], numerator=a, denominator=b)
        )
        was = previous.get(key)
        delta = None if val is None or was is None else val - was
        if val is not None and not PASS[op](val, target):
            hold.append(f"{label} — порог не достигнут")
        if was is not None and (
            val is None
            or (delta if op == "<=" or unit == "count" else -delta)
            > policy["regression_tolerance"]
        ):
            issue(
                "critical",
                "regression",
                r["scope"],
                "Регрессия · " + label,
                f"{was:g} → " + ("нет оценки" if val is None else f"{val:g}"),
                "Проверить изменения относительно базы и восстановить показатель.",
            )
        r["metrics"].append(
            dict(
                id=key,
                label=label,
                group=group,
                value=val,
                unit=unit,
                op=op,
                target=target,
                num=a,
                den=b,
                note=note,
                delta=delta,
            )
        )
