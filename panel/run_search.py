"""Run the search for a range of sizes from the control panel, keep the best at each size, and write a report.

  python panel/run_search.py --version 1|2 --from D1 --to D2 [--minutes M] [--seed S] [--keep-top K]
                             [--shortlist N] [--mask-to P (version 2)] [--name NAME]
  python panel/run_search.py --report-only D [--source v1|v2] [--name NAME]

For each size in order it runs the same code as the version's driver (run_size in software/quadratic_digits.py or
software/quadratic_digits_v2.py; nothing in software/ is changed), then at once:
  - saves the size to panel_runs/NAME.json (so an abort keeps the sizes already done),
  - counts the primes among n^2 + n + A for n below 100,000 on the processor,
  - appends a plain-text section to panel_runs/NAME.txt: A, digits, C to 10^6/10^7/10^8, the checks, the prime
    count against the expected count, and the comparison with the published value and with our earlier best.
--report-only builds the same report for the best A already in results/ at D digits, without the graphics card
(a test of the report code).
Never writes in results/.
"""
import argparse
import json
import math
import os
import re
import sys
import threading
import time

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import _paths  # noqa: E402  (puts software/ on the path)
import known  # noqa: E402
import versions  # noqa: E402
from check_formula import constant, is_prime  # noqa: E402

RUNS = os.path.join(_paths.ROOT, "panel_runs")
N_COUNT = 100_000
NAME = re.compile(r"^[A-Za-z0-9_.-]{1,100}$")


# ---------------------------------------------------------------- the drivers ----------
def load_driver(spec):
    """Import the version's driver (this starts cupy and the graphics card)."""
    import quadratic_digits as v1
    if spec["id"] == "v1":
        return v1, v1
    if spec["id"] == "v2":
        import quadratic_digits_v2 as v2
        return v2, v1
    if spec["id"] == "v3":
        import quadratic_digits_v3 as v3
        return v3, v1
    # a later version goes here: import its driver and return (driver, v1)
    raise SystemExit(f"unknown version {spec['id']}")


def prepare(drv, v1, out_json, o, spec):
    """Point the driver's saves at the panel's file and pass the settings to the driver's own functions."""
    v1.OUT = out_json
    drv.OUT = out_json
    if drv is not v1 and hasattr(drv, "v2"):
        drv.v2.OUT = out_json                          # version 3 imports version 2 too: never its file either
    if spec["id"] == "v3":
        return                                         # version 3 takes every setting directly (run_size's st)
    base_forced = drv.build_forced

    def forced(D_, m, seed=0, **kw):
        print(f"  progression {seed + o['seed']}: searching, about {m:.1f} minutes left", flush=True)
        s = base_forced(D_, m, seed=seed + o["seed"], **kw)
        if o["keep_top"] != 300:
            run = s.run
            s.run = lambda *a, **k: run(*a, **dict(k, keep_top=o["keep_top"]))
        return s
    drv.build_forced = forced
    base_filter = drv.digits_filter
    drv.digits_filter = lambda s, kept, D_, limit=20000: base_filter(s, kept, D_, limit=o["shortlist"])


def run_one(drv, spec, D, o, d):
    """One size. Returns the driver's entry for it (with "best", best first)."""
    if spec["id"] == "v2" and o.get("mask_to") and 13 <= D <= 19:
        # version 2's sweep with shallower masks, as its target_sweep, kept in the panel's file
        t0 = time.perf_counter()
        s = drv.build_sweep(D, mask_to=o["mask_to"])
        kept = s.run(keep_top=o["keep_top"], progress=False, cap=1 << 26)
        cands = drv.digits_filter(s, kept, D)
        best = drv.refine(s, cands) if cands else []
        return {"method": "sweep, masks to %d" % o["mask_to"], "config": s.cfg, "pairings_done": s.done_pairs,
                "complete": s.complete, "survivors": s.survivors, "window_share": s.window_share,
                "card_seconds": round(s.sieve_s, 1), "best": best, "total_seconds": round(time.perf_counter() - t0, 1)}
    if spec["id"] in ("v1", "v2"):
        return drv.run_size(D, o["minutes"], d)
    if spec["id"] == "v3":
        st = {"minutes": o["minutes"], "soft_last": o["soft_last"], "shortlist": o["shortlist"], "to_1e7": o["to_1e7"],
              "to_1e8": o["to_1e8"], "mask_to_sweep": o.get("mask_to"), "keep_top": o["keep_top"], "seed": o["seed"]}
        return drv.run_size(D, d, d["sizes"], st)
    # a later version goes here: return drv.run_size(...) with its settings
    raise SystemExit(f"unknown version {spec['id']}")


def method_text(D, rec, o):
    if D <= 12:
        return "every odd A of this size scored (complete)"
    if D <= 19:
        return rec.get("method", "sweep") + " (complete)" if rec.get("complete", True) else rec.get("method", "sweep") + " (not complete)"
    return f"forced search, {o['minutes']:g} minutes, {rec.get('seeds', '?')} progression(s) from seed {o['seed']}"


# ---------------------------------------------------------------- counting and the report ----------
def count_primes(a, n_max=N_COUNT):
    try:
        import gmpy2
        test, how = (lambda v: v > 1 and gmpy2.is_strong_bpsw_prp(gmpy2.mpz(v))), "BPSW probable-prime test (gmpy2), as the driver's count"
    except ImportError:
        test, how = is_prime, "Miller-Rabin with 12 bases"
    found, e = 0, 0.0
    for n in range(n_max):
        v = n * n + n + a
        if v > 2:
            e += 1 / math.log(v)
        if test(v):
            found += 1
    return found, e, how


def compare(ours_c, ours_a, other_c, other_a):
    if other_a is not None and str(other_a) == str(ours_a):
        return "equal (the same A)"
    diff = ours_c - other_c
    if abs(diff) <= 1e-6 * other_c:
        return "equal"
    return f"{'higher' if diff > 0 else 'lower'} by {abs(diff):.5f} ({100 * diff / other_c:+.2f}%)"


def size_section(D, rec, o, card_seconds):
    """Counts, checks and compares the best at D digits; returns (text, facts)."""
    best = (rec.get("best") or [None])[0]
    lines = [f"---- {D} digits ----"]
    if not best:
        lines.append("Nothing with this number of digits was found.")
        return "\n".join(lines) + "\n", {"found": False}
    a = int(best["A"])
    c6, c7, c8 = best["C_1e6"], best["C_1e7"], best["C_1e8"]
    spread = max(c6, c7, c8) - min(c6, c7, c8)
    t0 = time.perf_counter()
    c6_cpu, missed_cpu = constant(a, 10 ** 6)
    found, e, how = count_primes(a)
    t_count = time.perf_counter() - t0
    expected = 2 * c8 * e
    z = (found - expected) / math.sqrt(expected) if expected > 0 else float("nan")
    ok = lambda b: "confirmed" if b else "NOT CONFIRMED"  # noqa: E731
    lines += [
        f"A = {a}",
        f"Digits: {len(str(a))} ({ok(len(str(a)) == D)}: {D} wanted); A is {'odd' if a % 2 else 'EVEN'}",
        f"C over primes to 10^6: {c6:.6f}",
        f"C over primes to 10^7: {c7:.6f}",
        f"C over primes to 10^8: {c8:.6f}",
        f"The three agree to within 0.01: {ok(spread <= 0.01)} (largest difference {spread:.6f})",
        f"C to 10^6 again, on the processor in plain Python: {c6_cpu:.6f} ({ok(abs(c6_cpu - c6) < 1e-4 * c6)}: matches the card's value)",
        f"First primes not dodged: {', '.join(map(str, best.get('first_primes_not_dodged') or missed_cpu)) or 'none below 400'}",
        f"Prime count, n = 0 to {N_COUNT - 1:,}: {found:,} primes; expected from C: {expected:,.0f}; "
        f"C from the count: {found / e / 2:.5f}; difference {z:+.2f} standard deviations ({ok(abs(z) < 3)}: within 3)",
        f"  (each value tested with a {how}; random numbers of the same size would give about {e:,.0f} primes)",
    ]
    if "soft_missed" in best:
        lines.append("Soft filter prime missed: " + (", ".join(map(str, best["soft_missed"])) or "none"))
    if "rank_1e6" in best:
        lines.append(f"Where it ranked while refining (0 = first): first pass {best['rank_first_pass']:,} of "
                     f"{best.get('shortlist', 0):,} shortlisted, at 10^6 {best['rank_1e6']:,}, at 10^7 {best['rank_1e7']:,}")
    pub = known.published().get(D)
    if pub:
        lines.append(f"Published value at {D} digits: C = {pub['C']} ({pub['source']}); this run's C is "
                     + compare(c8, a, pub["C"], pub["A"]))
    else:
        lines.append(f"Published value at {D} digits: none found in results/round58_published.md")
    ours = known.ours(D)
    if ours:
        for k, b in ours.items():
            lines.append(f"Our earlier best, {k}: C = {b['C']:.5f}; this run's C is " + compare(c8, a, b["C"], b["A"]))
    else:
        lines.append("Our earlier best: none at this size")
    lines.append(f"Method: {method_text(D, rec, o)}")
    lines.append(f"Time: {card_seconds:.0f} s for the search and refining, {t_count:.0f} s for the checks and the count")
    facts = {"found": True, "A": str(a), "C_1e8": c8, "agree_0.01": spread <= 0.01, "C_1e6_cpu": c6_cpu,
             "primes_n_below_100000": found, "expected_sum": e, "expected_count": expected, "count_z": z,
             "published": pub, "ours": ours, "count_seconds": round(t_count, 1)}
    return "\n".join(lines) + "\n", facts


def settings_text(spec, o):
    out = []
    for k in spec["settings"]:
        s = versions.setting(spec, k)
        v = o.get(k)
        shown = "the driver's own" if v is None else (f"{v:g}" if isinstance(v, float) else str(v))
        dflt = spec["defaults"].get(k)
        out.append(f"  {s['label']}: {shown}" + ("" if v == dflt else "   (version default: "
                                                + ("the driver's own" if dflt is None else (f"{dflt:g}" if isinstance(dflt, float) else str(dflt))) + ")"))
    return "\n".join(out)


def write(path, text, mode="a"):
    with open(path, mode, encoding="utf-8") as f:
        f.write(text)


def save(path, d):
    tmp = path + ".tmp"
    with open(tmp, "w", encoding="utf-8") as f:
        json.dump(d, f, indent=1)
    os.replace(tmp, path)


def heartbeat(t0, stop):
    while not stop.wait(20):
        print(f"  still working: {time.perf_counter() - t0:.0f} s so far at this size", flush=True)


def finish_size(D, rec, o, seconds, d, out_json, out_txt, seed_offset=0):
    if seed_offset and D >= 20:                        # versions 1 and 2 number progressions from 0 in the driver
        for b in rec.get("best") or []:
            if "seed" in b:
                b["seed"] += seed_offset
    rec["best"] = (rec.get("best") or [])[:5]
    d["sizes"][str(D)] = rec
    save(out_json, d)                                   # the size is kept even if the checks below are aborted
    print(f"  {D} digits searched; checking and counting on the processor...", flush=True)
    text, facts = size_section(D, rec, o, seconds)
    rec["panel_checks"] = facts
    save(out_json, d)
    write(out_txt, text + "\n")
    print(text, flush=True)


# ---------------------------------------------------------------- main ----------
def header(spec, o, title, command):
    return (f"{title}\n{'=' * len(title)}\n"
            f"Version: {spec['name']}\n"
            f"Driver: {spec['driver']} (engine {spec['engine']})\n"
            f"Started: {time.strftime('%Y-%m-%d %H:%M:%S')}\n"
            f"Settings:\n{settings_text(spec, o)}\n"
            f"Command: {command}\n"
            "C is the Hardy-Littlewood constant on the scale where Euler's A = 41 gives 3.3197732.\n\n")


def opts_from(q, spec):
    o = dict(spec["defaults"])
    for k in spec["settings"]:
        v = getattr(q, k, None)
        if v is not None:
            o[k] = v
    for k in versions.SETTINGS:
        if k not in spec["settings"] and getattr(q, k, None) is not None:
            raise SystemExit(f"{versions.SETTINGS[k]['flag']} is not a setting of {spec['name']}")
    for k in spec["settings"]:
        s, v = versions.setting(spec, k), o.get(k)
        if v is None and s.get("optional"):
            continue
        if not s["min"] <= v <= s["max"]:
            raise SystemExit(f"{s['flag']} must be from {s['min']} to {s['max']}")
    if o["digits_from"] > o["digits_to"]:
        raise SystemExit("--from must not be larger than --to")
    if "to_1e8" in o and not o["to_1e8"] <= o["to_1e7"] <= o["shortlist"]:
        raise SystemExit("the refining steps must narrow: --to-1e8 <= --to-1e7 <= --shortlist")
    return o


def main(argv=None):
    ap = argparse.ArgumentParser(description="Search a range of sizes and report, saved apart from results/.")
    ap.add_argument("--version", type=int)
    ap.add_argument("--from", dest="digits_from", type=int)
    ap.add_argument("--to", dest="digits_to", type=int)
    ap.add_argument("--minutes", type=float)
    ap.add_argument("--seed", type=int)
    ap.add_argument("--keep-top", dest="keep_top", type=int)
    ap.add_argument("--shortlist", type=int)
    ap.add_argument("--mask-to", dest="mask_to", type=int)
    ap.add_argument("--soft-last", dest="soft_last", type=int)
    ap.add_argument("--to-1e7", dest="to_1e7", type=int)
    ap.add_argument("--to-1e8", dest="to_1e8", type=int)
    # a later version's new settings go here
    ap.add_argument("--name")
    ap.add_argument("--report-only", dest="report_only", type=int)
    ap.add_argument("--source", choices=[v["id"] for v in versions.VERSIONS], default="v1")
    q = ap.parse_args(argv)
    if q.name and not NAME.fullmatch(q.name):
        ap.error("--name may use only letters, digits, . _ and -")
    os.makedirs(RUNS, exist_ok=True)
    command = "python panel/run_search.py " + " ".join(a for a in (argv if argv is not None else sys.argv[1:]))

    if q.report_only is not None:
        return report_only(q, command)

    spec = versions.BY_ID.get(f"v{q.version}")
    if not spec:
        ap.error("--version must be one of " + ", ".join(str(v["number"]) for v in versions.VERSIONS))
    o = opts_from(q, spec)
    name = q.name or f"{spec['id']}_{o['digits_from']}-{o['digits_to']}digits_{time.strftime('%Y%m%d_%H%M%S')}"
    out_json, out_txt = os.path.join(RUNS, name + ".json"), os.path.join(RUNS, name + ".txt")
    d = {"panel": {"version": spec["id"], "name": spec["name"], "settings": o, "started": time.strftime("%Y-%m-%d %H:%M:%S"),
                   "command": command, "report": os.path.basename(out_txt)}, "sizes": {}, "failed": {}}
    save(out_json, d)
    write(out_txt, header(spec, o, f"Panel run {name}", command), "w")
    print(f"report: {out_txt}", flush=True)
    print(f"loading {spec['name']} (this starts the graphics card)...", flush=True)
    drv, v1 = load_driver(spec)
    prepare(drv, v1, out_json, o, spec)
    for D in range(o["digits_from"], o["digits_to"] + 1):
        print(f"size {D}: searching ({method_text(D, {}, o) if D <= 12 else ('sweep' if D <= 19 else 'forced search')})", flush=True)
        t0 = time.perf_counter()
        stop = threading.Event()
        threading.Thread(target=heartbeat, args=(t0, stop), daemon=True).start()
        try:
            rec = run_one(drv, spec, D, o, d)
        except Exception as e:                         # one size failing does not end the run
            stop.set()
            msg = f"---- {D} digits ----\nThe search at this size ended with an error: {type(e).__name__}: {e}\n\n"
            d["failed"][str(D)] = f"{type(e).__name__}: {e}"
            save(out_json, d)
            write(out_txt, msg)
            print(msg, flush=True)
            continue
        stop.set()
        finish_size(D, rec, o, time.perf_counter() - t0, d, out_json, out_txt,
                    seed_offset=o["seed"] if spec["id"] in ("v1", "v2") else 0)
    d["panel"]["finished"] = time.strftime("%Y-%m-%d %H:%M:%S")
    save(out_json, d)
    write(out_txt, f"Finished {d['panel']['finished']}: {len(d['sizes'])} size(s) done, {len(d['failed'])} with an error.\n")
    print(f"finished: saved to {out_json}", flush=True)
    return 0


def report_only(q, command):
    """The report for the best A already in results/ at D digits, without the card."""
    D = q.report_only
    fname = versions.BY_ID[q.source]["results"]
    rec = ((known.load_json(fname) or {}).get("sizes") or {}).get(str(D))
    if not rec or not rec.get("best"):
        raise SystemExit(f"no result at {D} digits in results/{fname}")
    spec = versions.BY_ID[q.source]
    rec = json.loads(json.dumps(rec))
    if isinstance(rec["best"], dict):
        rec["best"] = [rec["best"]]
    o = dict(spec["defaults"], digits_from=D, digits_to=D, minutes=(rec.get("settings") or {}).get("minutes") or rec.get("minutes") or spec["defaults"]["minutes"])
    name = q.name or f"report_{q.source}_{D}digits_{time.strftime('%Y%m%d_%H%M%S')}"
    out_json, out_txt = os.path.join(RUNS, name + ".json"), os.path.join(RUNS, name + ".txt")
    d = {"panel": {"version": spec["id"], "name": spec["name"], "settings": o, "started": time.strftime("%Y-%m-%d %H:%M:%S"),
                   "command": command, "report": os.path.basename(out_txt),
                   "report_only": f"results/{fname}, {D} digits; no search was run"}, "sizes": {}, "failed": {}}
    write(out_txt, header(spec, o, f"Report only: the best at {D} digits from results/{fname} (no search was run)", command), "w")
    finish_size(D, rec, dict(o, seed=0), rec.get("total_seconds") or 0.0, d, out_json, out_txt)
    d["panel"]["finished"] = time.strftime("%Y-%m-%d %H:%M:%S")
    save(out_json, d)
    write(out_txt, f"Finished {d['panel']['finished']}.\n")
    print(f"finished: saved to {out_json}", flush=True)
    return 0


if __name__ == "__main__":
    sys.exit(main())
