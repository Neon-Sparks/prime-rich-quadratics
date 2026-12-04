"""What is already known at each size: the project's own results and the published values. Standard library only
(used by the panel's server and by the search runner)."""
import json
import os
import re

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(HERE)
RESULTS = os.path.join(ROOT, "results")


def load_json(name):
    try:
        with open(os.path.join(RESULTS, name), encoding="utf-8") as f:
            return json.load(f)
    except (OSError, ValueError):
        return None


def first_best(rec):
    """The best entry for one size: "best" may be a list (best first) or a single dict."""
    if not isinstance(rec, dict):
        return None
    b = rec.get("best")
    if isinstance(b, list):
        b = b[0] if b else None
    if not isinstance(b, dict) or "A" not in b:
        return None
    c = b.get("C_1e8", b.get("C_1e7", b.get("C_1e6", b.get("C"))))
    return {"A": str(b["A"]), "C": c, "C_from_count": b.get("C_from_count"), "method": rec.get("method"),
            "seconds": rec.get("total_seconds"), "minutes": rec.get("minutes"), "seed": b.get("seed"),
            "not_dodged": b.get("first_primes_not_dodged")}


def published():
    """digits -> {C, A, source} from results/round58_published.md (its first table)."""
    out = {}
    try:
        with open(os.path.join(RESULTS, "round58_published.md"), encoding="utf-8") as f:
            lines = f.read().splitlines()
    except OSError:
        return out
    started = False
    for ln in lines:
        if ln.startswith("| digits"):
            started = True
            continue
        if not started:
            continue
        if not ln.startswith("|"):
            if out:
                break
            continue
        cells = [c.strip() for c in ln.strip().strip("|").split("|")]
        if len(cells) < 4 or set(cells[0]) <= set("-"):
            continue
        ds = [int(x) for x in re.findall(r"\d+", cells[0])]
        try:
            c = float(cells[1])
        except ValueError:
            continue
        a_cell = "|".join(cells[2:-1]).strip()
        src = re.sub(r"\s*\(.*\)\s*$", "", cells[-1]).strip()
        plain = bool(re.fullmatch(r"\d+", a_cell))
        for D in ds:
            out[D] = {"C": c, "A": a_cell if plain else None,
                      "A_note": None if plain else "A not printed in the source", "source": src}
    return out


def ours(D):
    """Our best at D digits: {"version 1": best, "version 2": best, "version 2 rerun TAG": best, ...}."""
    k, out = str(D), {}
    v1 = load_json("quadratic_digits.json") or {}
    v2 = load_json("quadratic_digits_v2.json") or {}
    b = first_best((v1.get("sizes") or {}).get(k))
    if b:
        out["version 1 (round 58)"] = b
    b = first_best((v2.get("sizes") or {}).get(k))
    if b:
        out["version 2 (round 59)"] = b
    for tag, recs in (v2.get("reruns") or {}).items():
        b = first_best(recs.get(k)) if isinstance(recs, dict) else None
        if b:
            out[f"version 2 rerun {tag}"] = b
    v3 = load_json("quadratic_digits_v3.json") or {}
    b = first_best((v3.get("sizes") or {}).get(k))
    if b:
        out["version 3 (round 60)"] = b
    for tag, recs in (v3.get("runs") or {}).items():
        b = first_best(recs.get(k)) if isinstance(recs, dict) else None
        if b:
            out[f"version 3 run {tag}"] = b
    return out
