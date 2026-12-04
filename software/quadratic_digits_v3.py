"""Round 60: the best C for n^2 + n + A at each number of digits of A, version 3. Versions 1 and 2
(software/quadratic_digits.py, software/quadratic_digits_v2.py) are not changed; this one borrows their pieces.

What is new in version 3 (each can be set, and set back to version 2's value):
  soft filters   the last SOFT_LAST filter primes are "soft": a candidate may miss at most one of them
                 (software/gpu_quadratics_soft.py). Version 2: 0.
  shortlist      how many candidates with the right number of digits go on to the exact product to 10^6
                 (version 2: 20,000), and how many of those go on to 10^7 and 10^8 (version 2: 400 and 40).
  sweep masks    at 13 to 19 digits, filter primes only up to MASK_TO (version 2: as many as kept the
                 survivors near 3e7, up to 163).
Every winner also records where it ranked at each step of the funnel, to show whether the shortlist is big enough.

  python software/quadratic_digits_v3.py run D1 D2 [MINUTES] [--soft-last S] [--shortlist N] [--mask-to P] [--tag T]
  python software/quadratic_digits_v3.py count [--tag T]     direct prime count for every winner (as test 68C)
Results: results/quadratic_digits_v3.json ("sizes" for the main run, "runs"/TAG for other settings)
"""
import argparse
import itertools
import json
import math
import os
import time
from multiprocessing import Pool

import numpy as np

import _paths
import gpu_quadratics as gq
import quadratic_digits as v1
import quadratic_digits_v2 as v2
from gpu_quadratics_soft import SoftSearch
from quadratics import small_primes

OUT = os.path.join(_paths.ROOT, "results", "quadratic_digits_v3.json")
DEFAULTS = dict(minutes=2.0, soft_last=4, shortlist=100_000, to_1e7=2000, to_1e8=200, mask_to_sweep=None,
                keep_top=300)
V2_SETTINGS = dict(minutes=2.0, soft_last=0, shortlist=20_000, to_1e7=400, to_1e8=40, mask_to_sweep=None,
                   keep_top=300)


def load():
    if os.path.exists(OUT):
        with open(OUT, encoding="utf-8") as f:
            return json.load(f)
    return {"sizes": {}}


def save(d):
    tmp = OUT + ".tmp"
    with open(tmp, "w", encoding="utf-8") as f:
        json.dump(d, f, indent=1)
    for _try in range(120):  # Windows refuses the swap while another program is reading the file
        try:
            os.replace(tmp, OUT)
            break
        except PermissionError:
            time.sleep(0.5)
    else:
        os.replace(tmp, OUT)


def soft_from(masks, soft_last, floor):
    """The first soft prime: the last `soft_last` filter primes, but never one at or below `floor`."""
    if not soft_last:
        return None
    soft = [q for q in masks[-soft_last:] if q > floor]
    return soft[0] if soft else None


def build_forced(D, minutes, seed=0, soft_last=DEFAULTS["soft_last"]):
    """Version 2's build_forced (same configuration, filters and window) with the last filter primes soft."""
    c = v1.forced_config(D, minutes)
    ps = small_primes(c["p0"] + 6000)
    forced = [p for p in ps if p <= c["p0"] and p != c["left_out"]]
    rest = iter(p for p in ps if p > c["p0"])
    take = lambda n: list(itertools.islice(rest, n))  # noqa: E731
    g2, g1, outer = take(c["n_g2"]), take(c["n_inner"]), take(c["n_outer"])
    pairs = math.prod((p - 1) // 2 for p in g2 + g1 + outer)
    doable = min(pairs, v1.RATE * minutes * 60)
    masks, est = ([c["left_out"]] if c["left_out"] else []), doable * (v1.mask_frac(c["left_out"]) if c["left_out"] else 1)
    for p in rest:
        if len(masks) >= 22 or (est < 3e7 and len(masks) >= 1 and masks[-1] > c["p0"]):
            break
        masks.append(p)
        est *= v1.mask_frac(p)
    sf = soft_from(masks, soft_last, c["p0"])
    s = SoftSearch(g1, g2, masks, forced=forced, g1_outer=outer, seed=seed, label=f"digits{D}",
                   window=(10 ** (D - 1), 10 ** D), soft_from=sf)
    s.cfg = dict(c, masks=len(masks), first_mask=masks[0], last_mask=masks[-1], est_survivors=est,
                 soft_primes=s.soft)
    return s


def build_sweep(D, mask_to=None, soft_last=DEFAULTS["soft_last"]):
    """Version 2's build_sweep (mask_to as there) with the last filter primes soft."""
    old = v1.build_sweep(D)
    qs = old.qs if mask_to is None else [p for p in small_primes(mask_to + 1) if p > max(old.g1 + old.g2)]
    sf = soft_from(qs, soft_last, max(old.g1 + old.g2))
    s = SoftSearch(old.g1, old.g2, qs, label=f"sweep{D}", window=(10 ** (D - 1), 10 ** D), soft_from=sf)
    s.cfg = dict(old.cfg, masks=len(qs), last_mask=qs[-1], soft_primes=s.soft)
    return s


def refine(s, cands, final=5, to_1e7=DEFAULTS["to_1e7"], to_1e8=DEFAULTS["to_1e8"]):
    """Version 1's refine with the funnel sizes as settings. cands are in first-pass order (best first); each
    winner also records its rank at each step (0 = first)."""
    odd = v1.primes_1e8()
    i6, i7 = int(np.searchsorted(odd, 10 ** 6)), int(np.searchsorted(odd, 10 ** 7))
    u1 = np.array([c[0] for c in cands], np.int64)
    u2 = np.array([c[1] for c in cands], np.int64)
    wr = np.array([c[2] for c in cands], np.uint8)
    l6 = s.chi_logsum(u1, u2, wr, odd[:i6])
    order6 = np.argsort(l6)[::-1]
    top = order6[:to_1e7]
    l7 = l6[top] + s.chi_logsum(u1[top], u2[top], wr[top], odd[i6:i7])
    top2 = np.argsort(l7)[::-1][:to_1e8]
    sel = top[top2]
    l8 = l7[top2] + s.chi_logsum(u1[sel], u2[sel], wr[sel], odd[i7:])
    rank6 = np.empty(len(l6), np.int64)
    rank6[order6] = np.arange(len(l6))
    out = []
    for r8, k in enumerate(np.argsort(l8)[::-1][:final]):
        idx = sel[k]
        a = s.value(u1[idx], u2[idx], wr[idx])
        miss = [p for p in small_primes(400)[1:] if gq.chi_py(a, p) != -1][:6]
        out.append({"A": str(a), "digits": len(str(a)), "C_1e6": float(np.exp(l6[idx])),
                    "C_1e7": float(np.exp(l7[top2[k]])), "C_1e8": float(np.exp(l8[k])),
                    "first_primes_not_dodged": miss,
                    "rank_first_pass": int(idx), "rank_1e6": int(rank6[idx]), "rank_1e7": int(k),
                    "shortlist": len(cands), "soft_missed": [p for p in getattr(s, "soft", []) if gq.chi_py(a, p) != -1]})
    return out


def run_size(D, d, store, st):
    """One size with settings st (a dict like DEFAULTS)."""
    t0 = time.perf_counter()
    fin = lambda s, c: refine(s, c, to_1e7=st["to_1e7"], to_1e8=st["to_1e8"]) if c else []  # noqa: E731
    if D <= 12:                                          # complete search, as versions 1 and 2
        cands, secs, total = v1.brute_size(D, keep=st["shortlist"])
        r = v1.refiner()
        best = fin(r, [r.split(a) for a in cands])
        rec = {"method": "every odd A of this size", "candidates_scored": total, "card_seconds": round(secs, 1),
               "complete": True}
    elif D <= 19:
        s = build_sweep(D, mask_to=st["mask_to_sweep"], soft_last=st["soft_last"])
        while True:                                      # version 2 kept every survivor
            try:
                kept = s.run(keep_top=st["shortlist"], progress=False, cap=1 << 26)
                break
            except RuntimeError as e:                    # too many survivors in one batch: smaller batches
                if "survivor buffer" not in str(e):
                    raise
                now = getattr(s, "batch_limit", min(s.n_in, (1 << 30) // s.W, 1 << 20))
                if now <= 1:
                    raise
                s.batch_limit = max(1, now // 4)
                print(f"  {D} digits: too many survivors in one batch, batch limit now {s.batch_limit:,}", flush=True)
        cands = v1.digits_filter(s, kept, D, limit=st["shortlist"])
        best = fin(s, cands)
        rec = {"method": "sweep", "config": s.cfg, "pairings_total": s.pairings, "pairings_done": s.done_pairs,
               "complete": s.complete, "survivors": s.survivors, "with_D_digits_refined": len(cands),
               "card_seconds": round(s.sieve_s, 1)}
    else:
        end = time.perf_counter() + st["minutes"] * 60
        best, seeds, pdone, surv, card = [], 0, 0, 0, 0.0
        seed0 = st.get("seed", 0)
        while True:
            left = (end - time.perf_counter()) / 60
            if seeds and left <= 0.05:
                break
            s = build_forced(D, max(left, 0.05), seed=seed0 + seeds, soft_last=st["soft_last"])
            kept = s.run(keep_top=st["keep_top"], progress=False, cap=1 << 26, minutes=max(left, 0.05))
            cands = v1.digits_filter(s, kept, D, limit=st["shortlist"])
            for b in fin(s, cands):
                b["seed"] = seed0 + seeds
                best.append(b)
            seeds += 1
            pdone, surv, card = pdone + s.done_pairs, surv + s.survivors, card + s.sieve_s
            if not s.complete:
                break
        best.sort(key=lambda b: -b["C_1e8"])
        best = best[:5]
        rec = {"method": "forced", "config": s.cfg, "forced_primes_up_to": max(s.forced),
               "seeds": seeds, "pairings_per_seed": s.pairings, "pairings_done": pdone,
               "last_seed_complete": s.complete, "survivors": surv, "card_seconds": round(card, 1)}
    rec.update(best=best, total_seconds=round(time.perf_counter() - t0, 1), settings=dict(st))
    store[str(D)] = rec
    save(d)
    b = best[0] if best else None
    print(f"{D:>3} digits: " + (f"C = {b['C_1e8']:.5f}  (1e6 {b['C_1e6']:.5f}, 1e7 {b['C_1e7']:.5f})  A = {b['A']}"
                               f"  ranks {b['rank_first_pass']}/{b['rank_1e6']}/{b['rank_1e7']}"
                               f"  soft missed {b['soft_missed']}" if b else "nothing found")
          + f"   [{rec['method']} v3, {rec['total_seconds']:.0f}s]", flush=True)
    return rec


LEDGER = os.path.join(_paths.ROOT, "results", "quadratic_runs_ledger.txt")


def new_seed():
    """A fresh starting seed for a run (1 to 10^9), drawn from the operating system's random source. A run uses the
    seeds S, S+1, S+2, ... (up to about 50 at a size), so a seed within 10,000 of any seed in the ledger is drawn again:
    no two runs ever search the same progressions."""
    import re
    import secrets
    used = []
    if os.path.exists(LEDGER):
        used = [int(x) for x in re.findall(r"seed (\d+)", open(LEDGER, encoding="utf-8").read())]
    while True:
        s = secrets.randbelow(10 ** 9) + 1
        if all(abs(s - u) > 10_000 for u in used):
            return s


def ledger(line):
    """One line per run in results/quadratic_runs_ledger.txt: when, which version, settings and seed."""
    with open(LEDGER, "a", encoding="utf-8") as f:
        f.write(time.strftime("%Y-%m-%d %H:%M:%S") + "  " + line + "\n")


def run(D1, D2, st, tag=None):
    d = load()
    store = d["sizes"] if tag is None else d.setdefault("runs", {}).setdefault(tag, {})
    d.setdefault("run_settings", {})[tag or "main"] = dict(st, sizes=[D1, D2])
    save(d)
    ledger(f"version 3  run {tag or 'main'}  sizes {D1}-{D2}  seed {st['seed']} (sizes of 20 digits and more use "
           f"seeds {st['seed']}, {st['seed']}+1, ... in turn)  " + ", ".join(f"{k}={v}" for k, v in st.items() if k != "seed"))
    print(f"version 3, run {tag or 'main'}: starting seed {st['seed']}", flush=True)
    if tag is None:
        d.setdefault("settings", dict(st))
    for D in range(D1, D2 + 1):
        if str(D) not in store:
            run_size(D, d, store, st)


def same(sizes):
    """Test 70B: with no soft primes, one progression run to the end keeps the same in-window survivors as
    version 2."""
    d = load()
    res = d.setdefault("test_70B", {})
    for D in sizes:
        keys = {}
        for ver in (2, 3):
            if D <= 19:
                s = v2.build_sweep(D) if ver == 2 else build_sweep(D, soft_last=0)
            else:
                s = v2.build_forced(D, 60, seed=0) if ver == 2 else build_forced(D, 60, seed=0, soft_last=0)
            u1, u2, wr, sc = s.run(keep_all=True, progress=False, cap=1 << 25)
            m = v2.in_window(s, u1, u2, wr, D)
            k = np.stack([u1[m], u2[m], wr[m].astype(np.int64)], axis=1)
            keys[ver] = (k[np.lexsort(k.T[::-1])], s.complete, s.sieve_s)
        ok = bool(np.array_equal(keys[2][0], keys[3][0]) and keys[2][1] and keys[3][1])
        res[str(D)] = {"same": ok, "in_window": int(len(keys[2][0])), "v2_seconds": round(keys[2][2], 2),
                       "v3_seconds": round(keys[3][2], 2)}
        save(d)
        print(f"70B {D} digits: version 2 {len(keys[2][0]):,} in window, version 3 (no soft primes) "
              f"{len(keys[3][0]):,} -> {'identical' if ok else 'DIFFERENT'}", flush=True)


def cost(sizes, minutes=1.0):
    """Test 70C: one minute with version 2's settings (S = 0, shortlist 20,000) and with the defaults."""
    d = load()
    res = d.setdefault("test_70C", {})
    for D in sizes:
        row = {}
        for name, st in (("v2 settings", V2_SETTINGS), ("defaults", DEFAULTS)):
            t0 = time.perf_counter()
            s = build_forced(D, minutes, seed=0, soft_last=st["soft_last"])
            kept = s.run(keep_top=st["keep_top"], progress=False, cap=1 << 26, minutes=minutes)
            t1 = time.perf_counter()
            cands = v1.digits_filter(s, kept, D, limit=st["shortlist"])
            best = refine(s, cands, to_1e7=st["to_1e7"], to_1e8=st["to_1e8"]) if cands else []
            row[name] = {"pairings_done": s.done_pairs, "survivors": s.survivors, "sieve_seconds": round(s.sieve_s, 1),
                         "shortlisted": len(cands), "refine_seconds": round(time.perf_counter() - t1, 1),
                         "best_C": best[0]["C_1e8"] if best else None,
                         "ranks": [best[0]["rank_first_pass"], best[0]["rank_1e6"], best[0]["rank_1e7"]] if best else None,
                         "soft_missed": best[0]["soft_missed"] if best else None}
            print(f"70C {D} digits, {name}: {s.done_pairs:.3g} pairings, {s.survivors:,} survivors, "
                  f"sieve {s.sieve_s:.0f}s, shortlist {len(cands):,}, refine {row[name]['refine_seconds']}s, "
                  f"best {row[name]['best_C']}, ranks {row[name]['ranks']}, soft missed {row[name]['soft_missed']}",
                  flush=True)
        row["pairings_ratio"] = row["defaults"]["pairings_done"] / row["v2 settings"]["pairings_done"]
        res[str(D)] = row
        save(d)


def count(tag=None, n_max=100_000):
    d = load()
    store = d["sizes"] if tag is None else d["runs"][tag]
    recs = [r for r in store.values() if r.get("best")]
    jobs = sorted({(int(r["best"][0]["A"]), n_max) for r in recs})
    with Pool(11) as pool:
        res = {a: (c, e) for a, c, e in pool.imap_unordered(v1.count_job, jobs)}
    for r in recs:
        b = r["best"][0]
        c, e = res[int(b["A"])]
        b["primes_n_below_100000"], b["expected_sum"] = c, e
        b["C_from_count"] = c / e / 2
        b["count_z"] = (c - 2 * b["C_1e8"] * e) / math.sqrt(2 * b["C_1e8"] * e)
    save(d)
    print("counted", len(jobs))


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("cmd", choices=("run", "count", "same", "cost"))
    ap.add_argument("nums", nargs="*", type=float, help="run: D1 D2 [MINUTES];  same / cost: the sizes")
    ap.add_argument("--soft-last", type=int, default=DEFAULTS["soft_last"])
    ap.add_argument("--shortlist", type=int, default=DEFAULTS["shortlist"])
    ap.add_argument("--to-1e7", type=int, default=DEFAULTS["to_1e7"])
    ap.add_argument("--to-1e8", type=int, default=DEFAULTS["to_1e8"])
    ap.add_argument("--mask-to", type=int, default=None, help="13-19 digits: filter primes only up to this")
    ap.add_argument("--keep-top", type=int, default=DEFAULTS["keep_top"])
    ap.add_argument("--seed", default="new",
                    help="starting seed: a number, or 'new' (the default) for a fresh random seed, which is recorded")
    ap.add_argument("--tag", default=None, help="store under runs/TAG instead of the main run")
    q = ap.parse_args()
    n = q.nums
    if q.cmd == "count":
        count(q.tag)
    elif q.cmd == "same":
        same([int(x) for x in n])
    elif q.cmd == "cost":
        cost([int(x) for x in n])
    else:
        if len(n) < 2:
            ap.error("run needs D1 D2 [MINUTES]")
        seed = new_seed() if q.seed == "new" else int(q.seed)
        tag = q.tag if q.tag or q.seed != "new" else f"seed{seed}"     # a new seed never goes into the main run
        st = dict(minutes=n[2] if len(n) > 2 else DEFAULTS["minutes"], soft_last=q.soft_last, shortlist=q.shortlist,
                  to_1e7=q.to_1e7, to_1e8=q.to_1e8, mask_to_sweep=q.mask_to, keep_top=q.keep_top, seed=seed)
        run(int(n[0]), int(n[1]), st, tag)


if __name__ == "__main__":
    main()
