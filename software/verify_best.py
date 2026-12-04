"""Verify the best formula at each size by an interval for C instead of the class number (test 70M).

The interval comes from te Riele and Williams (2003), formula (3-2), a form of Bach's bound, as in round 19
(software/bach_bound.py): with all primes below 2T (T = 5e8), C is proven to lie in [C_low, C_high] assuming the
Riemann hypothesis for the one Dirichlet L-function L(s, chi_D), the kind a computer-checked proof released on
20 November 2026 is reported to cover. Seconds per formula on the card, at any size.

  python software/verify_best.py [--all]     the best A at each size not yet verified (--all: also every other winner)
Results: results/quadratic_verified.json (by A); the record (results/quadratic_record.md) shows them.
"""
import datetime
import json
import os
import sys
import time

import _paths
import quadratic_record as qr
import bach_bound as bb
from bach_bound import cp

OUT = os.path.join(_paths.ROOT, "results", "quadratic_verified.json")
T = 5 * 10 ** 8


def load():
    return json.load(open(OUT, encoding="utf-8")) if os.path.exists(OUT) else {}


def save(v):
    with open(OUT + ".tmp", "w", encoding="utf-8") as f:
        json.dump(v, f, indent=1)
    for _try in range(120):  # Windows refuses the swap while another program is reading the file
        try:
            os.replace(OUT + ".tmp", OUT)
            break
        except PermissionError:
            time.sleep(0.5)
    else:
        os.replace(OUT + ".tmp", OUT)


def main():
    every = "--all" in sys.argv
    rec, done = qr.build(), load()
    cert = json.load(open(qr.CERT, encoding="utf-8")) if os.path.exists(qr.CERT) else {}
    todo = []
    for D, v in rec.items():
        for e in ([v["best"]] if v["best"] else []) + (v["others"] if every else []):
            if e["A"] not in done and e["A"] not in [a for _, a, _ in todo]:
                todo.append((int(D), e["A"], e["C_1e8"]))
    if not todo:
        print("nothing to verify")
        return
    t0 = time.perf_counter()
    primes = bb.primes_upto(10 ** 9)
    primes = primes[primes < 2 * T]
    pg = cp.asarray(primes)
    w = bb.Weights(T, primes)
    print(f"{len(todo)} formulas; set-up {time.perf_counter() - t0:.0f}s", flush=True)
    bad = 0
    for D, A, est in sorted(todo):
        t1 = time.perf_counter()
        r = bb.interval(int(A), T, primes, pg, w)
        ok_est = r["C_low"] <= est <= r["C_high"]
        exact = cert.get(A, {}).get("C_exact")
        ok_exact = exact is None or r["C_low"] <= exact <= r["C_high"]
        bad += (not ok_est) + (not ok_exact)
        done[A] = {"digits": D, "C_low": round(r["C_low"], 6), "C_high": round(r["C_high"], 6),
                   "C_estimate": round(r["C_estimate"], 7), "half_width_percent": round(100 * r["bound_on_log"], 4),
                   "T": T, "method": "interval from te Riele and Williams (2003) formula (3-2), primes below 2T",
                   "assumption": "Riemann hypothesis for L(s, chi_D) (reported proven, Lean, 20 Nov 2026)",
                   "estimate_to_1e8_inside": ok_est, "exact_inside": None if exact is None else ok_exact,
                   "seconds": round(time.perf_counter() - t1, 1), "date": datetime.date.today().isoformat()}
        save(done)
        print(f"{D:>3} digits: {r['C_low']:.5f} < C < {r['C_high']:.5f}  (estimate {est:.5f}"
              f"{'' if ok_est else ' OUTSIDE'}{'' if exact is None else f', exact {exact:.5f}' + ('' if ok_exact else ' OUTSIDE')})",
              flush=True)
    qr.write(qr.build())
    print(f"DONE {len(todo)} in {time.perf_counter() - t0:.0f}s; {bad} outside", flush=True)


if __name__ == "__main__":
    main()
