"""The record of every winning formula n^2 + n + A, by digits of A: each run's winner at each size (so nothing is
lost when a later run beats it), the seed that found it, the version and run, and its certification if it has one
(results/quadratic_certified.json, written by software/certify_best.py).

  python software/quadratic_record.py      writes results/quadratic_record.json and results/quadratic_record.md

C is the sum over primes up to 10^8 unless certified; a certified C comes from the class number h (PARI's
quadclassunit, which assumes GRH), C = (2/3) / L(1, chi) x product, L(1, chi) = pi h / sqrt|D|, D = 1 - 4A.
"""
import json
import os
import time
import re

import _paths

RES = os.path.join(_paths.ROOT, "results")
OUT_J = os.path.join(RES, "quadratic_record.json")
OUT_M = os.path.join(RES, "quadratic_record.md")
CERT = os.path.join(RES, "quadratic_certified.json")
VER = os.path.join(RES, "quadratic_verified.json")


def read(name):
    try:
        return json.load(open(os.path.join(RES, name), encoding="utf-8"))
    except (OSError, ValueError):
        return None


def winners():
    """Every winner: (digits, entry). One per size per run, plus our earlier unrestricted searches."""
    out = []
    for name, ver in (("quadratic_digits.json", "version 1"), ("quadratic_digits_v2.json", "version 2"),
                      ("quadratic_digits_v3.json", "version 3"), ("quadratic_digits_v4.json", "version 4")):
        d = read(name) or {}
        rs = d.get("run_settings", {})
        stores = [("main run (seed 0)" if ver != "version 1" else "main run", "sizes", d.get("sizes", {}))]
        stores += [(f"rerun {t}", t, s) for t, s in d.get("reruns", {}).items()]
        stores += [(f"run {t}", t, s) for t, s in d.get("runs", {}).items()]
        for label, tag, s in stores:
            for k, r in s.items():
                if not k.isdigit() or not isinstance(r, dict):
                    continue
                b = r.get("best")
                b = b[0] if isinstance(b, list) and b else b
                if not isinstance(b, dict) or "C_1e8" not in b:
                    continue
                D = int(k)
                st = r.get("settings") or rs.get(tag) or {}
                if D <= 12:
                    how, seed = "every odd A of this size", None
                elif D <= 19:
                    how, seed = "sweep (does not depend on a seed)", None
                else:
                    how, seed = "forced progression", b.get("seed", 0)
                out.append((D, {"A": str(b["A"]), "C_1e8": round(b["C_1e8"], 7), "C_1e6": round(b.get("C_1e6", 0), 6),
                                "seed": seed, "found_by": f"{ver}, {label}", "method": how,
                                "minutes": st.get("minutes"), "soft_missed": b.get("soft_missed"),
                                "settings": {k2: v for k2, v in st.items() if k2 != "sizes"} or None}))
    for name in ("gpu_forced131_seed0.json", "gpu_forced401_seed0.json"):
        d = read(name) or {}
        for c in d.get("candidates", []):
            out.append((len(str(c["A"])), {"A": str(c["A"]), "C_1e8": round(c["C_1e8"], 7), "seed": d.get("seed", 0),
                                           "found_by": f"round 3 ({d.get('label')}), 10 minutes, no size limit",
                                           "method": "forced progression", "minutes": 10, "soft_missed": None,
                                           "settings": None}))
    return out


def published():
    pub = {}
    for line in open(os.path.join(RES, "round58_published.md"), encoding="utf-8"):
        m = re.match(r"\|\s*(\d+)\s*\|\s*(\d\.\d+)\s*\|\s*([^|]*)\|\s*([^|]*)\|", line)   # A may be "(prime D)"
        if m:
            D = int(m.group(1))
            a = m.group(3).strip()
            if D not in pub or float(m.group(2)) > pub[D]["C"]:
                pub[D] = {"C": float(m.group(2)), "A": a if a.isdigit() else None, "source": m.group(4).strip()}
    return pub


def build():
    cert = (json.load(open(CERT, encoding="utf-8")) if os.path.exists(CERT) else {})
    ver = (json.load(open(VER, encoding="utf-8")) if os.path.exists(VER) else {})
    by = {}
    for D, e in winners():
        lst = by.setdefault(D, [])
        old = next((x for x in lst if x["A"] == e["A"]), None)
        if old:
            old.setdefault("also_found_by", []).append(e["found_by"])
            continue
        e["D"] = str(1 - 4 * int(e["A"]))
        c = cert.get(e["A"])
        if c:
            e["certified"] = {k: c[k] for k in ("h", "class_group", "C_exact", "method", "assumption", "seconds", "date")
                              if k in c}
        v = ver.get(e["A"])
        if v:
            e["verified"] = {k: v[k] for k in ("C_low", "C_high", "half_width_percent", "assumption", "date")}
        lst.append(e)
    pub = published()
    rec = {}
    for D in sorted(set(by) | set(pub)):
        lst = sorted(by.get(D, []), key=lambda e: -(e.get("certified", {}).get("C_exact") or e["C_1e8"]))
        rec[str(D)] = {"best": lst[0] if lst else None, "others": lst[1:], "published": pub.get(D)}
    return rec


def write(rec):
    with open(OUT_J + ".tmp", "w", encoding="utf-8") as f:
        json.dump(rec, f, indent=1)
    for _try in range(120):  # Windows refuses the swap while another program is reading the file
        try:
            os.replace(OUT_J + ".tmp", OUT_J)
            break
        except PermissionError:
            time.sleep(0.5)
    else:
        os.replace(OUT_J + ".tmp", OUT_J)
    L = ["# Record: best C for n^2 + n + A at each number of digits of A",
         "",
         "Built by `quadratic_record.py` from every run (all versions, seeds and reruns). C is the sum over primes",
         "up to 10^8 unless certified. Certified = exact C from the class number h of D = 1 - 4A (PARI `quadclassunit`,",
         "which assumes GRH; the same kind of assumption as the published values). Euler's 41 = 3.3197732.",
         "Verified range: C proven to lie in it, assuming the Riemann hypothesis for the one L-function of D (reported",
         "proven, 20 Nov 2026); from `verify_best.py`, seconds per formula on the card.",
         "Seed: for sizes of 20 digits and more, the seed of the progression that found A (same seed, same search).",
         "",
         "\"New high\" marks a size whose C is above every smaller size in this table.",
         "",
         "| digits | C | new high | verified range | certified? | A | seed | found by | published C |",
         "|---|---|---|---|---|---|---|---|---|"]
    top = 0.0
    for D, r in rec.items():
        b, p = r["best"], r["published"]
        ptxt = f"{p['C']:.7f}" if p else "-"
        if not b:
            L.append(f"| {D} | - | - | - | - | - | - | - | {ptxt} |")
            continue
        c = b.get("certified")
        ctxt = f"yes, h = {c['h']:,}, exact C = {c['C_exact']:.7f}" if c else "not yet"
        C = c["C_exact"] if c else b["C_1e8"]
        high = "yes" if C > top else ""
        top = max(top, C)
        vv = b.get("verified")
        vtxt = f"{vv['C_low']:.5f} to {vv['C_high']:.5f}" if vv else "not yet"
        L.append(f"| {D} | {C:.7f} | {high} | {vtxt} | {ctxt} | {b['A']} | {b['seed'] if b['seed'] is not None else '-'} | "
                 f"{b['found_by']} | {ptxt} |")
    L += ["", "Every other run's winner at each size is kept in `results/quadratic_record.json` (\"others\")."]
    with open(OUT_M, "w", encoding="utf-8") as f:
        f.write("\n".join(L) + "\n")
    write_tsv(rec)


def write_tsv(rec):
    """The same best-at-each-size table as tab-separated values (for spreadsheets), written with the record."""
    out = ["digits\tC\tC_exact_from_class_number\tverified_low\tverified_high\tA\tseed\tfound_by"]
    for D, r in rec.items():
        b = r["best"]
        if not b:
            continue
        c, v = b.get("certified") or {}, b.get("verified") or {}
        out.append("\t".join(str(x) for x in (D, f"{b['C_1e8']:.7f}", c.get("C_exact", ""), v.get("C_low", ""),
                                                v.get("C_high", ""), b["A"], "" if b["seed"] is None else b["seed"],
                                                b["found_by"])))
    with open(os.path.join(RES, "quadratic_best_by_digits.tsv"), "w", encoding="utf-8") as f:
        f.write("\n".join(out) + "\n")


if __name__ == "__main__":
    r = build()
    write(r)
    n = sum(1 for v in r.values() if v["best"])
    nc = sum(1 for v in r.values() if v["best"] and v["best"].get("certified"))
    print(f"{n} sizes with a formula, {nc} certified; {sum(len(v['others']) for v in r.values())} earlier winners kept")
