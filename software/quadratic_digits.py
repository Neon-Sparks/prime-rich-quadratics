"""Round 58: the best n^2 + n + A found for every number of digits of A from 2 to 200.

The method is the one that found the 69-digit constant (tests 3 and 4), aimed at one size at a time:
  2 to 12 digits   every odd A of that size scored on the card (nothing left out), then refined
  13 to 19 digits  the round 2 sweep: every A below a primorial that dodges the small primes
  20 to 200        the round 3 forced search: A = A0 + L*t dodges every prime up to p0 by construction,
                   the card searches t for a fixed time; p0 and the group sizes are chosen so that
                   A has the wanted number of digits
Each candidate's C is refined with the product over primes to 10^6, 10^7 and 10^8, as before.
Pass/fail marks: TESTS.md, round 58.

  python software/quadratic_digits.py plan                 the configuration for every size, nothing run
  python software/quadratic_digits.py run D1 D2 [MINUTES]  sizes D1..D2 (skips sizes already done); MINUTES per forced size
  python software/quadratic_digits.py run D1 D2 [MINUTES] --seed S|new
        added in round 63: the same search, but the forced sizes use seeds S, S+1, ... (instead of 0, 1, ...),
        the results go to "runs"/seedS and the run gets a line in results/quadratic_runs_ledger.txt.
        Without --seed nothing changes.
  python software/quadratic_digits.py sweep-check          sweeps at 10, 11 and 12 digits as well (test 68A, ii)
  python software/quadratic_digits.py count                direct count of primes for every winner (test 68C)
Results: results/quadratic_digits.json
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
import gpu_quadratics as gq
from gpu_quadratics import cp, Search
from quadratics import small_primes, log_factor_table

OUT = os.path.join(_paths.ROOT, "results", "quadratic_digits.json")
RATE = 4.0e11                      # pairings a second on this card, measured in rounds 2 and 3 (lower end)
SCORE_TO = 3000                    # first-pass score: odd primes below this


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


def mask_frac(p):
    return (p - 1) / (2 * p)


# ------------------------------------------------------------------ the configuration for each size ----------
def forced_config(D, minutes):
    """Forced primes up to p0 and the search groups, chosen so that L*M is close to 10^D. L*M is always a
    primorial; to land between two primorials one forced prime r may be left out of L (it becomes a filter,
    so every candidate still dodges it, but it no longer multiplies the size of A)."""
    ps = small_primes(5000)
    best = None
    for i, p0 in enumerate(ps):
        if i == 0:
            continue                                   # at least 2 and 3 forced
        forced, rest = ps[:i + 1], ps[i + 1:]
        L = math.prod(forced)
        if math.log10(L) > D + 3:
            break
        n_g2 = 3 if p0 < 250 else 2
        for n_inner, n_outer, r in itertools.product((2, 3), (0, 1, 2, 3), [None] + forced[2:]):
            groups = rest[:n_g2 + n_inner + n_outer]
            LM = L * math.prod(groups) // (r or 1)
            lg = math.log10(LM)
            if lg < D - 0.5:
                continue
            frac = 0.9 * 10 ** D / LM if lg >= D else (LM - 10 ** (D - 1)) / LM
            key = (min(round(frac, 1), 0.8), n_inner == 3, n_outer == 2, r is None, -(r or 0))
            if best is None or key > best[0]:
                best = (key, dict(p0=p0, n_g2=n_g2, n_inner=n_inner, n_outer=n_outer, left_out=r,
                                  frac=frac, log10_LM=lg))
    return best[1]


def build_forced(D, minutes, seed=0):
    c = forced_config(D, minutes)
    ps = small_primes(c["p0"] + 6000)
    forced = [p for p in ps if p <= c["p0"] and p != c["left_out"]]
    rest = iter(p for p in ps if p > c["p0"])
    take = lambda n: list(itertools.islice(rest, n))  # noqa: E731
    g2, g1, outer = take(c["n_g2"]), take(c["n_inner"]), take(c["n_outer"])
    # pairings: t classes dodging every group prime
    pairs = math.prod((p - 1) // 2 for p in g2 + g1 + outer)
    doable = min(pairs, RATE * minutes * 60)
    masks, est = ([c["left_out"]] if c["left_out"] else []), doable * (mask_frac(c["left_out"]) if c["left_out"] else 1)
    for p in rest:                                     # enough masks to keep the survivors to a few tens of millions
        if len(masks) >= 22 or (est < 3e7 and len(masks) >= 1 and masks[-1] > c["p0"]):
            break
        masks.append(p)
        est *= mask_frac(p)
    s = Search(g1, g2, masks, forced=forced, g1_outer=outer, seed=seed, label=f"digits{D}")
    s.cfg = dict(c, masks=len(masks), first_mask=masks[0], last_mask=masks[-1], est_survivors=est)
    return s


def build_sweep(D):
    """Every A below the smallest primorial of at least 10^D that dodges the group and mask primes."""
    ps = small_primes(5000)
    k = next(i for i in range(1, len(ps)) if math.prod(ps[:i + 1]) >= 10 ** D)
    grp = ps[:k + 1]
    g2 = [p for p in grp if p <= 23]
    g1 = [p for p in grp if p > 23]
    M = math.prod(grp)
    pairs = math.prod(1 if p <= 3 else (p - 1) // 2 for p in grp)
    share = 0.9 * 10 ** D / M
    masks, est = [], pairs
    for p in ps[k + 1:]:                               # keep_all: at most ~3e7 survivors in all
        if len(masks) >= 22 or (est < 3e7 and len(masks) >= 1):
            break
        masks.append(p)
        est *= mask_frac(p)
    s = Search(g1, g2, masks, label=f"sweep{D}")
    s.cfg = dict(primorial_of=grp[-1], masks=len(masks), last_mask=masks[-1], est_survivors=est,
                 share_with_D_digits=share)
    return s


# ------------------------------------------------------------------ 2 to 12 digits: every odd A ----------
BRUTE = r'''
extern "C" __global__ void brute(const unsigned int* rbase, const unsigned int* ps, const int* toff,
        const float* tab, int nps, unsigned int n, float thr, unsigned int* counter, unsigned int cap,
        unsigned int* out_k, float* out_s) {
    unsigned int k = blockIdx.x * blockDim.x + threadIdx.x;      // A = base + 2k
    if (k >= n) return;
    float acc = 0.0f;
    for (int j = 0; j < nps; j++) {
        unsigned int p = ps[j];
        unsigned int r = (unsigned int)(((unsigned long long)rbase[j] + 2ULL * k) % p);
        acc += tab[toff[j] + r];
    }
    if (acc > thr) {
        unsigned int pos = atomicAdd(counter, 1u);
        if (pos < cap) { out_k[pos] = k; out_s[pos] = acc; }
    }
}
'''
_brute = cp.RawKernel(BRUTE, "brute")


def refiner():
    """A Search with L = 1 and M above 10^12, used only for its exact product over primes (chi_logsum)."""
    return Search([17, 19, 23, 29, 31, 37], [2, 3, 5, 7, 11, 13], [41], label="refiner")


def brute_size(D, keep=20000):
    lo, hi = 10 ** (D - 1), 10 ** D
    lo += 1 - lo % 2                                   # first odd A
    total = (hi - lo + 1) // 2
    ps = [p for p in small_primes(SCORE_TO) if p > 2]
    d_ps = cp.asarray(np.array(ps, np.uint32))
    d_off = cp.asarray(np.concatenate([[0], np.cumsum(ps)[:-1]]).astype(np.int32))
    d_tab = cp.asarray(np.concatenate([log_factor_table(p) for p in ps]))
    chunk = 1 << 27
    cap = 1 << 22
    counter = cp.zeros(1, cp.uint32)
    out_k, out_s = cp.empty(cap, cp.uint32), cp.empty(cap, cp.float32)
    best_a, best_s = np.zeros(0, np.int64), np.zeros(0, np.float32)
    thr = -1e9
    t0 = time.perf_counter()
    for start in range(0, total, chunk):
        n = min(chunk, total - start)
        base = lo + 2 * start
        rbase = cp.asarray(np.array([base % p for p in ps], np.uint32))
        while True:
            counter[0] = 0
            _brute(((n + 255) // 256,), (256,), (rbase, d_ps, d_off, d_tab, np.int32(len(ps)), np.uint32(n),
                                                np.float32(thr), counter, np.uint32(cap), out_k, out_s))
            m = int(counter[0])
            if m <= cap:
                break
            thr = float(cp.sort(out_s)[-keep]) if keep < cap else thr + 0.5     # too many: raise the bar and redo
        if m:
            a = base + 2 * cp.asnumpy(out_k[:m]).astype(np.int64)
            best_a = np.concatenate([best_a, a])
            best_s = np.concatenate([best_s, cp.asnumpy(out_s[:m])])
            if len(best_s) > keep:
                o = np.argsort(best_s)[::-1][:keep]
                best_a, best_s = best_a[o], best_s[o]
                thr = float(best_s[-1])
    o = np.argsort(best_s)[::-1]
    return [int(x) for x in best_a[o]], time.perf_counter() - t0, total


# ------------------------------------------------------------------ refining ----------
_PR = None


def primes_1e8():
    global _PR
    if _PR is None:
        _PR = gq.primes_upto(10 ** 8)[1:]              # odd primes
    return _PR


def refine(s, cands, final=5):
    """cands: list of (u1, u2, wrap) in first-pass order. Returns the best `final` with C to 1e6, 1e7, 1e8."""
    odd = primes_1e8()
    i6, i7 = int(np.searchsorted(odd, 10 ** 6)), int(np.searchsorted(odd, 10 ** 7))
    u1 = np.array([c[0] for c in cands], np.int64)
    u2 = np.array([c[1] for c in cands], np.int64)
    wr = np.array([c[2] for c in cands], np.uint8)
    l6 = s.chi_logsum(u1, u2, wr, odd[:i6])
    top = np.argsort(l6)[::-1][:400]
    l7 = l6[top] + s.chi_logsum(u1[top], u2[top], wr[top], odd[i6:i7])
    top2 = np.argsort(l7)[::-1][:40]
    sel = top[top2]
    l8 = l7[top2] + s.chi_logsum(u1[sel], u2[sel], wr[sel], odd[i7:])
    out = []
    for k in np.argsort(l8)[::-1][:final]:
        idx = sel[k]
        a = s.value(u1[idx], u2[idx], wr[idx])
        miss = [p for p in small_primes(400)[1:] if gq.chi_py(a, p) != -1][:6]
        out.append({"A": str(a), "digits": len(str(a)), "C_1e6": float(np.exp(l6[idx])),
                    "C_1e7": float(np.exp(l7[top2[k]])), "C_1e8": float(np.exp(l8[k])),
                    "first_primes_not_dodged": miss})
    return out


def digits_filter(s, kept, D, limit=20000):
    """The kept survivors whose A has exactly D digits, best first-pass score first (at most `limit`)."""
    u1, u2, wr, sc = kept
    order = np.argsort(sc)[::-1]
    lo, hi = 10 ** (D - 1), 10 ** D
    out, scores = [], []
    for k in order:
        a = s.value(u1[k], u2[k], wr[k])
        if lo <= a < hi:
            out.append((int(u1[k]), int(u2[k]), int(wr[k])))
            scores.append(float(sc[k]))
            if len(out) >= limit:
                break
    return out


def run_size(D, minutes, d, store=None, seed0=0):
    t0 = time.perf_counter()
    if D <= 12:
        cands, secs, total = brute_size(D)
        r = refiner()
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
               "card_seconds": round(s.sieve_s, 1)}
    else:
        # forced: one progression (seed) after another until the time is used; a large size never
        # finishes its first progression, a small one finishes many (round 3 used seeds the same way)
        end = time.perf_counter() + minutes * 60
        best, seeds, pdone, surv, card = [], 0, 0, 0, 0.0
        while True:
            left = (end - time.perf_counter()) / 60
            if seeds and left <= 0.05:
                break
            s = build_forced(D, max(left, 0.05), seed=seed0 + seeds)
            kept = s.run(keep_top=300, progress=False, cap=1 << 25, minutes=max(left, 0.05))
            cands = digits_filter(s, kept, D)
            for b in (refine(s, cands) if cands else []):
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
    rec.update(best=best, total_seconds=round(time.perf_counter() - t0, 1))
    (d["sizes"] if store is None else store)[str(D)] = rec
    save(d)
    b = best[0] if best else None
    print(f"{D:>3} digits: " + (f"C = {b['C_1e8']:.5f}  (1e6 {b['C_1e6']:.5f}, 1e7 {b['C_1e7']:.5f})  A = {b['A']}"
                               if b else "nothing found") + f"   [{rec['method']}, {rec['total_seconds']:.0f}s]", flush=True)
    return rec


def run(D1, D2, minutes, seed=None):
    d = load()
    if seed is None:
        d.setdefault("minutes_per_forced_size", minutes)
        for D in range(D1, D2 + 1):
            if str(D) in d["sizes"]:
                continue
            run_size(D, minutes, d)
        return
    import quadratic_digits_v3 as v3                   # round 63: a run with its own seed, kept apart
    tag = f"seed{seed}"
    store = d.setdefault("runs", {}).setdefault(tag, {})
    d.setdefault("run_settings", {})[tag] = dict(minutes=minutes, seed=seed, sizes=[D1, D2])
    save(d)
    v3.ledger(f"version 1  run {tag}  sizes {D1}-{D2}  seed {seed} (sizes of 20 digits and more use seeds "
              f"{seed}, {seed}+1, ... in turn)  minutes={minutes}")
    print(f"version 1, run {tag}: starting seed {seed}", flush=True)
    for D in range(D1, D2 + 1):
        if str(D) not in store:
            run_size(D, minutes, d, store=store, seed0=seed)


def sweep_check():
    """Test 68A (ii): the sweep method at 10, 11 and 12 digits, where the complete search gives the answer."""
    d = load()
    out = {}
    for D in (10, 11, 12):
        s = build_sweep(D)
        kept = s.run(keep_all=True, progress=False, cap=1 << 25)
        cands = digits_filter(s, kept, D)
        best = refine(s, cands)
        out[str(D)] = {"best": best[:3], "config": s.cfg}
        print(f"sweep at {D} digits: best A = {best[0]['A']}, C = {best[0]['C_1e8']:.5f}", flush=True)
    d["sweep_check"] = out
    save(d)


def plan():
    for D in range(12, 201):
        if D <= 19:
            s_desc = "sweep"
            ps = small_primes(100)
            k = next(i for i in range(1, len(ps)) if math.prod(ps[:i + 1]) >= 10 ** D)
            print(f"{D:>3}: sweep below {ps[k]}#")
        else:
            c = forced_config(D, 2)
            print(f"{D:>3}: forced to {c['p0']} (left out {c['left_out']}), groups {c['n_g2']}+{c['n_inner']}+{c['n_outer']}, "
                  f"L*M has {c['log10_LM']:.2f} digits, share with {D} digits {c['frac']:.2f}")


# ------------------------------------------------------------------ test 68C: count the primes ----------
def count_job(job):
    import gmpy2
    a, n_max = job
    count, expected = 0, 0.0
    for n in range(n_max):
        v = n * n + n + a
        expected += 1 / math.log(v)
        if gmpy2.is_strong_bpsw_prp(gmpy2.mpz(v)):
            count += 1
    return a, count, expected


def count(n_max=100_000):
    d = load()
    jobs = [(int(r["best"][0]["A"]), n_max) for r in d["sizes"].values() if r.get("best")]
    with Pool(11) as pool:
        res = {a: (c, e) for a, c, e in pool.imap_unordered(count_job, jobs)}
    for D, r in d["sizes"].items():
        if not r.get("best"):
            continue
        b = r["best"][0]
        c, e = res[int(b["A"])]
        b["primes_n_below_100000"], b["expected_sum"] = c, e
        b["C_from_count"] = c / e / 2
        b["count_z"] = (c - 2 * b["C_1e8"] * e) / math.sqrt(2 * b["C_1e8"] * e)
    save(d)
    print("counted", len(jobs))


if __name__ == "__main__":
    a = sys.argv[1:]
    if a[:1] == ["plan"]:
        plan()
    elif a[:1] == ["run"]:
        sd = None
        if "--seed" in a:
            i = a.index("--seed")
            sd = a[i + 1]
            del a[i:i + 2]
            if sd == "new":
                import quadratic_digits_v3 as v3
                sd = v3.new_seed()
            sd = int(sd)
        run(int(a[1]), int(a[2]), float(a[3]) if len(a) > 3 else 2.0, seed=sd)
    elif a[:1] == ["sweep-check"]:
        sweep_check()
    elif a[:1] == ["count"]:
        count()
    else:
        print(__doc__)
