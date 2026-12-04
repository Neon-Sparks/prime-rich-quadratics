"""Round 59: round 58 again with focusing (version 2). The round 58 program, software/quadratic_digits.py, is not
changed; this one borrows its pieces and swaps the search for FocusSearch (software/gpu_quadratics_focus.py), which
only visits the A with the wanted number of digits. Everything else (configurations, seeds, time per size,
refining) is the same, so the two can be compared size by size.

  python software/quadratic_digits_v2.py run D1 D2 [MINUTES]     as in version 1 (skips sizes already done)
  python software/quadratic_digits_v2.py same D1 D2 ...          test 69A: one progression run to the end both ways
  python software/quadratic_digits_v2.py speed D1 D2 ...         test 69B: one minute each way, pairings per second
  python software/quadratic_digits_v2.py rerun D MINUTES TAG     a longer run at one size (ideas 1 and 2), kept apart
  python software/quadratic_digits_v2.py target-sweep D MASK_TO TAG   a sweep with shallower masks (test 69D)
  python software/quadratic_digits_v2.py count                   direct prime count for every winner (as test 68C)
Results: results/quadratic_digits_v2.json (rerun results under "reruns")
"""
import itertools
import json
import math
import os
import sys
import time
from multiprocessing import Pool

import numpy as np

import _paths
import quadratic_digits as v1
from gpu_quadratics_focus import FocusSearch
from gpu_quadratics import Search
from quadratics import small_primes

OUT = os.path.join(_paths.ROOT, "results", "quadratic_digits_v2.json")
mask_frac, forced_config, refine, digits_filter = v1.mask_frac, v1.forced_config, v1.refine, v1.digits_filter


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


def build_forced(D, minutes, seed=0, focus=True):
    """Version 1's build_forced, line for line, with the size window added."""
    c = forced_config(D, minutes)
    ps = small_primes(c["p0"] + 6000)
    forced = [p for p in ps if p <= c["p0"] and p != c["left_out"]]
    rest = iter(p for p in ps if p > c["p0"])
    take = lambda n: list(itertools.islice(rest, n))  # noqa: E731
    g2, g1, outer = take(c["n_g2"]), take(c["n_inner"]), take(c["n_outer"])
    pairs = math.prod((p - 1) // 2 for p in g2 + g1 + outer)
    doable = min(pairs, v1.RATE * minutes * 60)
    masks, est = ([c["left_out"]] if c["left_out"] else []), doable * (mask_frac(c["left_out"]) if c["left_out"] else 1)
    for p in rest:
        if len(masks) >= 22 or (est < 3e7 and len(masks) >= 1 and masks[-1] > c["p0"]):
            break
        masks.append(p)
        est *= mask_frac(p)
    win = (10 ** (D - 1), 10 ** D) if focus else None
    s = FocusSearch(g1, g2, masks, forced=forced, g1_outer=outer, seed=seed, label=f"digits{D}", window=win)
    s.cfg = dict(c, masks=len(masks), first_mask=masks[0], last_mask=masks[-1], est_survivors=est)
    return s


def build_sweep(D, focus=True, mask_to=None):
    """Version 1's build_sweep with the size window added. mask_to: use the mask primes only up to this bound
    (fewer hard filters, more survivors; version 1 used as many as kept the survivors near 3e7)."""
    old = v1.build_sweep(D)
    qs = old.qs if mask_to is None else [p for p in small_primes(mask_to + 1) if p > max(old.g1 + old.g2)]
    win = (10 ** (D - 1), 10 ** D) if focus else None
    s = FocusSearch(old.g1, old.g2, qs, label=f"sweep{D}", window=win)
    s.cfg = dict(old.cfg, masks=len(qs), last_mask=qs[-1]) if mask_to else old.cfg
    return s


def target_sweep(D, mask_to, tag):
    """A sweep at D digits with shallower masks, keeping the best 300 a batch (test 69D)."""
    d = load()
    store = d.setdefault("reruns", {}).setdefault(tag, {})
    t0 = time.perf_counter()
    s = build_sweep(D, mask_to=mask_to)
    kept = s.run(keep_top=300, progress=False, cap=1 << 26)
    cands = digits_filter(s, kept, D)
    best = refine(s, cands) if cands else []
    rec = {"method": "sweep, masks to %d" % mask_to, "config": s.cfg, "pairings_done": s.done_pairs,
           "complete": s.complete, "survivors": s.survivors, "window_share": s.window_share,
           "card_seconds": round(s.sieve_s, 1), "best": best, "total_seconds": round(time.perf_counter() - t0, 1)}
    store[str(D)] = rec
    save(d)
    b = best[0]
    print(f"{D:>3} digits: C = {b['C_1e8']:.5f}  A = {b['A']}   [{rec['method']}, {rec['total_seconds']:.0f}s, "
          f"{s.survivors:,} survivors]", flush=True)


def run_size(D, minutes, d, store=None):
    t0 = time.perf_counter()
    if D <= 12:                                         # complete search: nothing to focus, same as version 1
        cands, secs, total = v1.brute_size(D)
        r = v1.refiner()
        best = refine(r, [r.split(a) for a in cands])
        rec = {"method": "every odd A of this size", "candidates_scored": total, "card_seconds": round(secs, 1),
               "complete": True}
    elif D <= 19:
        s = build_sweep(D)
        kept = s.run(keep_all=True, progress=False, cap=1 << 25)
        cands = digits_filter(s, kept, D)
        best = refine(s, cands) if cands else []
        rec = {"method": "sweep", "config": s.cfg, "pairings_total": s.pairings, "pairings_done": s.done_pairs,
               "complete": s.complete, "survivors": s.survivors, "with_D_digits_refined": len(cands),
               "window_share": s.window_share, "words_visited": s.words_visited,
               "card_seconds": round(s.sieve_s, 1)}
    else:
        end = time.perf_counter() + minutes * 60
        best, seeds, pdone, surv, card, words = [], 0, 0, 0, 0.0, 0
        while True:
            left = (end - time.perf_counter()) / 60
            if seeds and left <= 0.05:
                break
            s = build_forced(D, max(left, 0.05), seed=seeds)
            kept = s.run(keep_top=300, progress=False, cap=1 << 25, minutes=max(left, 0.05))
            cands = digits_filter(s, kept, D)
            for b in (refine(s, cands) if cands else []):
                b["seed"] = seeds
                best.append(b)
            seeds += 1
            pdone, surv, card, words = pdone + s.done_pairs, surv + s.survivors, card + s.sieve_s, words + s.words_visited
            if not s.complete:
                break
        best.sort(key=lambda b: -b["C_1e8"])
        best = best[:5]
        rec = {"method": "forced", "config": s.cfg, "forced_primes_up_to": max(s.forced),
               "seeds": seeds, "pairings_per_seed": s.pairings, "pairings_done": pdone,
               "window_share": s.window_share, "words_visited": words, "words_per_seed": s.n1 * s.W,
               "last_seed_complete": s.complete, "survivors": surv, "card_seconds": round(card, 1)}
    rec.update(best=best, total_seconds=round(time.perf_counter() - t0, 1), minutes=minutes)
    (store if store is not None else d["sizes"])[str(D)] = rec
    save(d)
    b = best[0] if best else None
    print(f"{D:>3} digits: " + (f"C = {b['C_1e8']:.5f}  (1e6 {b['C_1e6']:.5f}, 1e7 {b['C_1e7']:.5f})  A = {b['A']}"
                               if b else "nothing found") + f"   [{rec['method']} v2, {rec['total_seconds']:.0f}s]", flush=True)
    return rec


def run(D1, D2, minutes):
    d = load()
    d.setdefault("minutes_per_forced_size", minutes)
    for D in range(D1, D2 + 1):
        if str(D) not in d["sizes"]:
            run_size(D, minutes, d)


def rerun(D, minutes, tag):
    """A longer run at one size. Version 2's forced search with the seeds counted from 1000, so the
    progressions differ from the 2-minute runs; kept under d["reruns"][tag]."""
    d = load()
    store = d.setdefault("reruns", {}).setdefault(tag, {})
    if str(D) in store:
        return
    global build_forced
    base = build_forced
    build_forced = lambda D_, m, seed=0, focus=True: base(D_, m, seed=seed + 1000, focus=focus)  # noqa: E731
    try:
        run_size(D, minutes, d, store=store)
    finally:
        build_forced = base


# ------------------------------------------------------------------ test 69A: the same survivors ----------
def in_window(s, u1, u2, wr, D):
    """Boolean array: A = A0 + L*t has D digits, t = M2*u1 + M1*u2 - M*wrap (exact, Python integers)."""
    t = (u1.astype(object) * s.M2 + u2.astype(object) * s.M1 - wr.astype(object) * s.M)
    a = s.A0 + s.L * t
    return np.array([10 ** (D - 1) <= int(x) < 10 ** D for x in a], bool)


def same(sizes):
    d = load()
    res = d.setdefault("test_69A", {})
    for D in sizes:
        out = {}
        for focus in (False, True):
            if D <= 19:
                s = build_sweep(D, focus=focus)
            else:
                s = build_forced(D, 60, seed=0, focus=focus)
            u1, u2, wr, sc = s.run(keep_all=True, progress=False, cap=1 << 25)
            m = in_window(s, u1, u2, wr, D)
            key = np.stack([u1[m], u2[m], wr[m].astype(np.int64)], axis=1)
            key = key[np.lexsort(key.T[::-1])]
            out[focus] = (key, s.sieve_s, len(u1), s.complete)
        k0, k1 = out[False][0], out[True][0]
        ok = bool(k0.shape == k1.shape and np.array_equal(k0, k1) and out[False][3] and out[True][3])
        res[str(D)] = {"same": ok, "in_window": int(len(k0)), "old_survivors": out[False][2],
                       "new_survivors": out[True][2], "old_seconds": round(out[False][1], 2),
                       "new_seconds": round(out[True][1], 2)}
        save(d)
        print(f"69A {D} digits: old {len(k0):,} in window, new {len(k1):,} -> {'identical' if ok else 'DIFFERENT'}"
              f"  (card {out[False][1]:.1f}s v {out[True][1]:.1f}s)", flush=True)


# ------------------------------------------------------------------ test 69B: speed ----------
def speed(sizes, minutes=1.0):
    d = load()
    res = d.setdefault("test_69B", {})
    for D in sizes:
        row = {}
        for focus in (False, True):
            s = build_forced(D, minutes, seed=0, focus=focus)
            s.run(keep_top=300, progress=False, cap=1 << 25, minutes=minutes)
            share = s.window_share if focus else _share(s, D)
            row["new" if focus else "old"] = {"pairings_done": s.done_pairs, "card_seconds": round(s.sieve_s, 2),
                                              "window_share": share, "complete": s.complete,
                                              "in_window_per_second": s.done_pairs * share / s.sieve_s}
        row["ratio"] = row["new"]["in_window_per_second"] / row["old"]["in_window_per_second"]
        res[str(D)] = row
        save(d)
        print(f"69B {D} digits: share {row['new']['window_share']:.2f}, in-window pairings a second "
              f"old {row['old']['in_window_per_second']:.3g}, new {row['new']['in_window_per_second']:.3g}, "
              f"ratio {row['ratio']:.2f}", flush=True)


def _share(s, D):
    tlo = min(max(-((s.A0 - 10 ** (D - 1)) // s.L), 0), s.M)
    thi = min(max(-((s.A0 - 10 ** D) // s.L), 0), s.M)
    return (thi - tlo) / s.M


# ------------------------------------------------------------------ prime counts ----------
def count(n_max=100_000):
    d = load()
    recs = [r for r in d["sizes"].values() if r.get("best")]
    for tag in d.get("reruns", {}).values():
        recs += [r for r in tag.values() if r.get("best")]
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


if __name__ == "__main__":
    a = sys.argv[1:]
    if a[:1] == ["run"]:
        run(int(a[1]), int(a[2]), float(a[3]) if len(a) > 3 else 2.0)
    elif a[:1] == ["same"]:
        same([int(x) for x in a[1:]])
    elif a[:1] == ["speed"]:
        speed([int(x) for x in a[1:]])
    elif a[:1] == ["target-sweep"]:
        target_sweep(int(a[1]), int(a[2]), a[3])
    elif a[:1] == ["rerun"]:
        rerun(int(a[1]), float(a[2]), a[3])
    elif a[:1] == ["count"]:
        count()
    else:
        print(__doc__)
