"""Отдельные поля серий для контроля чисел. Никаких входов из текста НИР."""

import json
import re
import sys
from collections import Counter
from math import comb

from audit_nir import key, obj, read, root


def calc():
    """Восстанавливает числовые поля отчёта из таблиц, примеров и протоколов перебора."""
    d = obj("nir.json")
    hist = read("inputs/atlas.csv")
    wheels = [v for v in hist if v["kind"] == "P"]
    orig = read("inputs/Q.csv")
    alg = read("results/algorithms.csv")
    wc = obj("results/wheel_catalogs.json")["totals"]
    cc = obj("results/catalogs.json")["totals"]
    lower = Counter(u["check"] for u in read("inputs/lower.csv") if int(u["w"]) > 1)
    partial = Counter(
        (int(u["D2"]) > int(u["GRE_lower"]), int(u["GRE_upper"]) > int(u["D2"]))
        for u in orig
        if u["GRE_proved"] == "0"
    )
    assert sum(partial.values()) == d["Q"]["extra"]
    assert partial[False, False] == 0
    for z in d["diff"].values():
        z["all"] = z["win"] + z["lose"]
    p, q = d["P"], d["Q"]
    p.update(
        nocomp=sum(int(v["k"]) + 1 != int(v["n"]) for v in wheels),
        current=wc["checked"],
    )
    q.update(
        local_extra=q["local"] - q["loc_init"],
        countonly=q["known"] - q["full"],
        explicit=cc["explicit"]["catalogues"],
        implicit=cc["implicit"]["catalogues"],
        examples=cc["implicit"]["checked"],
        families=cc["implicit"]["local_rows"],
        current=cc["explicit"]["checked"],
        both=partial[True, True],
        up=partial[True, False],
        down=partial[False, True],
        outside=lower.pop("outside"),
        balance=lower.pop("vacancy via integer balancing"),
        limited=lower.pop("endpoint inequalities and equality case"),
    )
    assert q["moore"] == lower.pop("Moore")
    q["special"] = sum(lower.values())
    assert wc["catalogues"] == p["full"] and q["explicit"] + q["implicit"] == q["full"]
    assert q["examples"] == 3 * q["families"]
    d["totals"] = dict(
        main=len(hist),
        records=len(read("results/graphqa.csv")),
        controls=len(alg),
        controlP=sum(u["w"] == "1" for u in alg),
        controlQ=sum(u["w"] != "1" for u in alg),
        leaves=sum(int(v["leaves"]) for v in alg),
    )
    seven = read("results/seven.csv")
    d["matrix"] = {
        h: {k: sum(int(v[k]) for v in seven if v["H"] == h) for k in ["s" + str(i + 1) for i in range(7)]}
        for h in "PQ"
    }
    d["order"] = {
        s: k
        for s, k in zip(
            ("matrices", "survivors", "types"),
            map(
                int,
                re.fullmatch(
                    r"matrices sorted-row (\d+), cliques reach <=4 (\d+), types (\d+)",
                    (root / "results/seven.log").read_text().strip(),
                ).groups(),
            ),
        )
    }
    assert d["order"]["types"] == len({row["type"] for row in seven})
    dist = obj("results/family.json")
    d["P7"]["vertices"] = dist["P7"]["n"] * dist["P7"]["w"]
    d["Q7"]["pairs"] = sum(dist["Q7"]["distances"])
    assert d["Q7"]["pairs"] == comb(d["P7"]["vertices"], 2)
    assert dist["P7"]["F2"] == dist["Q7"]["F2"]
    d["hard"] = {}
    for wi in wheels:
        if wi["lower"] == "Moore":
            continue
        n, k, _, _ = key(wi)
        t = 1
        while 1 + k * sum((k - 1) ** j for j in range(t)) < n:
            t += 1
        d["hard"]["p" + str(n)] = dict(n=n, k=k, moore=t, d=int(wi["D"]))
    return d


def main():
    """Сверяет сводку с fields_nir.json и поддерживает отдельную выгрузку при первом запуске."""
    d = calc()
    if "--export" in sys.argv:
        with (root / "fields_nir.json").open("x", encoding="utf-8") as f:
            json.dump(d, f, sort_keys=True, ensure_ascii=False, indent=2)
            f.write("\n")
    else:
        assert obj("fields_nir.json") == d
    print("OK. Сводные поля заново вычислены из каталогов, исходных CSV и контрольных расчётов.")


if __name__ == "__main__":
    main()
