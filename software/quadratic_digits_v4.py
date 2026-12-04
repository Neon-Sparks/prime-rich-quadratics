"""Round 61: the best C for n^2 + n + A at each number of digits of A, version 4. Versions 1 to 3 are not changed;
this one borrows their pieces and swaps version 3's "one miss among the last four filter primes" for a penalty
budget (software/gpu_quadratics_budget.py): a candidate may miss any filter primes whose combined cost stays within
BUDGET (a fraction of C; 0.01 = 1%). Everything else is as version 3 (shortlist, funnel, ranks, seeds, ledger).

  python software/quadratic_digits_v4.py run D1 D2 [MINUTES] [--budget B] [--shortlist N] [--seed S|new] [--tag T]
        [--sweep-budget B | 13:B13,14:B14,...] [--sweep-shortlist N]   (13 to 19 digits only; round 62 doubled the
        sweep with these: per-size budgets that let twice as many A through the filter, and a shortlist of 100,000)
  python software/quadratic_digits_v4.py compare SEED D ...   test 70J: version 3 and version 4 at two budgets, same seed
Results: results/quadratic_digits_v4.json ("runs"/TAG; a new seed goes to runs/seedS)
"""
import argparse
import itertools
import json
import math
import os
import time

import _paths
import quadratic_digits as v1
import quadratic_digits_v3 as v3
from gpu_quadratics_budget import BudgetSearch
from quadratics import small_primes

OUT = os.path.join(_paths.ROOT, "results", "quadratic_digits_v4.json")
DEFAULTS = dict(minutes=3.0, budget=0.01, shortlist=50_000, to_1e7=2000, to_1e8=200, mask_to_sweep=None, keep_top=300)


def load():
    if os.path.exists(OUT):
        with open(OUT, encoding="utf-8") as f:
            return json.load(f)
    return {"runs": {}}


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


def build_forced(D, minutes, seed=0, budget=DEFAULTS["budget"]):
    """Version 2's build_forced (configuration, filters, window) with the penalty budget on the filter primes
    above the forced primes."""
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
    s = BudgetSearch(g1, g2, masks, forced=forced, g1_outer=outer, seed=seed, label=f"digits{D}",
                     window=(10 ** (D - 1), 10 ** D), budget=budget)
    s.cfg = dict(c, masks=len(masks), first_mask=masks[0], last_mask=masks[-1], est_survivors=est,
                 weights=dict(zip(map(str, masks), s.weights)))
    return s


def build_sweep(D, mask_to=None, budget=DEFAULTS["budget"]):
    old = v1.build_sweep(D)
    qs = old.qs if mask_to is None else [p for p in small_primes(mask_to + 1) if p > max(old.g1 + old.g2)]
    s = BudgetSearch(old.g1, old.g2, qs, label=f"sweep{D}", window=(10 ** (D - 1), 10 ** D), budget=budget)
    s.cfg = dict(old.cfg, masks=len(qs), last_mask=qs[-1], weights=dict(zip(map(str, qs), s.weights)))
    return s


def run_search(s, D, **kw):
    """s.run, repeated with smaller batches if one batch has more survivors than the buffer holds."""
    while True:
        try:
            return s.run(**kw)
        except RuntimeError as e:
            if "survivor buffer" not in str(e):
                raise
            now = getattr(s, "batch_limit", min(s.n_in, (1 << 30) // s.W, 1 << 20))
            if now <= 1:
                raise
            s.batch_limit = max(1, now // 4)
            print(f"  {D} digits: too many survivors in one batch, batch limit now {s.batch_limit:,}", flush=True)


def run_size(D, d, store, st, quiet=False):
    t0 = time.perf_counter()
    fin = lambda s, c: v3.refine(s, c, to_1e7=st["to_1e7"], to_1e8=st["to_1e8"]) if c else []  # noqa: E731
    if D <= 12:
        cands, secs, total = v1.brute_size(D, keep=st["shortlist"])
        r = v1.refiner()
        best = fin(r, [r.split(a) for a in cands])
        rec = {"method": "every odd A of this size", "candidates_scored": total, "card_seconds": round(secs, 1),
               "complete": True}
    elif D <= 19:
        sb = st.get("sweep_budget") or {}
        bud = sb.get(str(D), st["budget"]) if isinstance(sb, dict) else sb
        short = st.get("sweep_shortlist") or st["shortlist"]
        s = build_sweep(D, mask_to=st["mask_to_sweep"], budget=bud)
        kept = run_search(s, D, keep_top=short, progress=False, cap=1 << 26)
        cands = v1.digits_filter(s, kept, D, limit=short)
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
            s = build_forced(D, max(left, 0.05), seed=seed0 + seeds, budget=st["budget"])
            kept = run_search(s, D, keep_top=st["keep_top"], progress=False, cap=1 << 26, minutes=max(left, 0.05))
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
    if not quiet:
        head = (f"C = {b['C_1e8']:.5f}  (1e6 {b['C_1e6']:.5f}, 1e7 {b['C_1e7']:.5f})  A = {b['A']}"
                f"  ranks {b['rank_first_pass']}/{b['rank_1e6']}/{b['rank_1e7']}  missed {b['soft_missed']}"
                if b else "nothing found")
        tail = f"   [{rec['method']} v4, {rec['total_seconds']:.0f}s"
        tail += f", {rec['survivors']:,} survivors]" if "survivors" in rec else "]"
        print(f"{D:>3} digits: " + head + tail, flush=True)
    return rec


def run(D1, D2, st, tag):
    d = load()
    store = d.setdefault("runs", {}).setdefault(tag, {})
    d.setdefault("run_settings", {})[tag] = dict(st, sizes=[D1, D2])
    save(d)
    v3.ledger(f"version 4  run {tag}  sizes {D1}-{D2}  seed {st['seed']} (sizes of 20 digits and more use seeds "
              f"{st['seed']}, {st['seed']}+1, ... in turn)  " + ", ".join(f"{k}={v}" for k, v in st.items() if k != "seed"))
    print(f"version 4, run {tag}: starting seed {st['seed']}", flush=True)
    for D in range(D1, D2 + 1):
        if str(D) not in store:
            run_size(D, d, store, st)


def compare(seed, sizes, minutes=3.0):
    """Test 70J: at each size, version 3 (one miss among the last four) and version 4 at budgets of 1% and 2%,
    all with the same seed, the same minutes and the same shortlist (50,000)."""
    d = load()
    res = d.setdefault("test_70J", {"seed": seed})
    v3.ledger(f"test 70J  versions 3 and 4 compared  sizes {sizes}  seed {seed}  minutes={minutes}, shortlist=50000")
    for D in sizes:
        row = res.setdefault(str(D), {})
        for name in ("v3 last 4", "v4 1%", "v4 2%"):
            if name in row:
                continue
            if name == "v3 last 4":
                st = dict(v3.DEFAULTS, minutes=minutes, shortlist=50_000, seed=seed)
                dd = {"sizes": {}}
                v3save, v3.save = v3.save, (lambda _d: None)
                try:
                    rec = v3.run_size(D, dd, dd["sizes"], st)
                finally:
                    v3.save = v3save
            else:
                st = dict(DEFAULTS, minutes=minutes, shortlist=50_000, seed=seed,
                          budget=0.01 if name == "v4 1%" else 0.02)
                dd = {"x": {}}
                sv = globals()["save"]
                globals()["save"] = lambda _d: None
                try:
                    rec = run_size(D, dd, dd["x"], st, quiet=True)
                finally:
                    globals()["save"] = sv
            b = rec["best"][0] if rec["best"] else {}
            row[name] = {"C": b.get("C_1e8"), "A": b.get("A"), "missed": b.get("soft_missed"),
                         "survivors": rec.get("survivors"), "pairings": rec.get("pairings_done") or rec.get("pairings_total"),
                         "seeds": rec.get("seeds"), "seconds": rec["total_seconds"]}
            save(d)
            r = row[name]
            print(f"70J {D} digits, {name}: C = {r['C']:.5f}  missed {r['missed']}  "
                  f"{(r['survivors'] or 0):,} survivors, {r['pairings'] or 0:.3g} pairings, "
                  f"{r['seeds']} seeds, {r['seconds']:.0f}s", flush=True)


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("cmd", choices=("run", "compare"))
    ap.add_argument("nums", nargs="*", type=float)
    ap.add_argument("--budget", type=float, default=DEFAULTS["budget"])
    ap.add_argument("--shortlist", type=int, default=DEFAULTS["shortlist"])
    ap.add_argument("--to-1e7", type=int, default=DEFAULTS["to_1e7"])
    ap.add_argument("--to-1e8", type=int, default=DEFAULTS["to_1e8"])
    ap.add_argument("--mask-to", type=int, default=None)
    ap.add_argument("--keep-top", type=int, default=DEFAULTS["keep_top"])
    ap.add_argument("--sweep-budget", default=None,
                    help="budget for the sweeps at 13 to 19 digits: one number, or per size as 13:0.026,14:0.026,...")
    ap.add_argument("--sweep-shortlist", type=int, default=None, help="shortlist for the sweeps (default --shortlist)")
    ap.add_argument("--seed", default="new")
    ap.add_argument("--tag", default=None)
    q = ap.parse_args()
    n = q.nums
    if q.cmd == "compare":
        seed = v3.new_seed() if q.seed == "new" else int(q.seed)
        compare(seed, [int(x) for x in n])
        return
    if len(n) < 2:
        ap.error("run needs D1 D2 [MINUTES]")
    seed = v3.new_seed() if q.seed == "new" else int(q.seed)
    st = dict(minutes=n[2] if len(n) > 2 else DEFAULTS["minutes"], budget=q.budget, shortlist=q.shortlist,
              to_1e7=q.to_1e7, to_1e8=q.to_1e8, mask_to_sweep=q.mask_to, keep_top=q.keep_top, seed=seed)
    if q.sweep_budget:
        sbs = q.sweep_budget
        st["sweep_budget"] = (dict((k, float(v)) for k, v in (x.split(":") for x in sbs.split(","))) if ":" in sbs
                              else float(sbs))
    if q.sweep_shortlist:
        st["sweep_shortlist"] = q.sweep_shortlist
    run(int(n[0]), int(n[1]), st, q.tag or f"seed{seed}")


if __name__ == "__main__":
    main()
