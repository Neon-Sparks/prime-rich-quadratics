"""Test 2: prime-rich quadratics n^2 + n + A (Ulam spiral diagonals).

Pass/fail criteria are fixed in TESTS.md. CPU only: Python + numpy.
Run:  python software/quadratics.py
"""
import json
import math
import os
import random
import time
from multiprocessing import Pool

import numpy as np
import _paths

A_MAX = 10 ** 10
WHEEL = [3, 5, 7, 11, 13, 17]        # built into the wheel
HARD = [19, 23]                      # must also be dodged
SCORE_P = 2000                       # first-pass score uses primes below this
REFINE_P = 100_000                   # refined score for the best
REFINE_TOP = 2000
N_CHECK = 100_000                    # held-back check: n = 0 .. N_CHECK-1
TOP = 20
CONTROLS = 20
MR_BASES = (2, 3, 5, 7, 11, 13, 17)  # exact below 3.4e14
OUT = os.path.join(_paths.ROOT, "results")


def small_primes(limit):
    s = np.ones(limit, bool)
    s[:2] = False
    for i in range(2, int(limit ** 0.5) + 1):
        if s[i]:
            s[i * i::i] = False
    return [int(p) for p in np.nonzero(s)[0]]


def log_factor_table(p):
    """t[A mod p] = log(1 - chi/(p-1)), chi = Legendre symbol of 1-4A mod p."""
    sq = np.zeros(p, bool)
    r = np.arange(p, dtype=np.int64)
    sq[(r * r) % p] = True
    d = (1 - 4 * r) % p
    chi = np.where(d == 0, 0, np.where(sq[d], 1, -1))
    return np.log(1 - chi / (p - 1)).astype(np.float32)


def dodges(p):
    """Boolean table: A mod p for which n^2+n+A is never divisible by p."""
    bad = {(-(n * n + n)) % p for n in range(p)}
    return np.array([a not in bad for a in range(p)])


def is_prime(n):
    if n < 2:
        return False
    for p in MR_BASES:
        if n % p == 0:
            return n == p
    d, s = n - 1, 0
    while d % 2 == 0:
        d //= 2
        s += 1
    for a in MR_BASES:
        x = pow(a, d, n)
        if x in (1, n - 1):
            continue
        for _ in range(s - 1):
            x = x * x % n
            if x == n - 1:
                break
        else:
            return False
    return True


def check(a):
    count, expected, run, in_run = 0, 0.0, 0, True
    for n in range(N_CHECK):
        v = n * n + n + a
        if v > 2:
            expected += 1 / math.log(v)
        if is_prime(v):
            count += 1
            if in_run:
                run += 1
        else:
            in_run = False
    return a, count, expected, run


def ranks(x):
    x = np.asarray(x, float)
    order = np.argsort(x, kind="stable")
    r = np.empty(len(x))
    r[order] = np.arange(len(x))
    _, inv, cnt = np.unique(x, return_inverse=True, return_counts=True)
    return (np.bincount(inv, r) / cnt)[inv]


def score_exact(a, primes):
    """Density estimate for one A with plain Python ints (used for controls and small A)."""
    total = math.log(2)
    for p in primes:
        if p == 2:
            continue
        d = (1 - 4 * a) % p
        chi = 0 if d == 0 else (1 if pow(d, (p - 1) // 2, p) == 1 else -1)
        total += math.log(1 - chi / (p - 1))
    return math.exp(total)


def main():
    os.makedirs(OUT, exist_ok=True)
    t0 = time.perf_counter()

    # Stage 1: intersect the allowed residue classes of every wheel prime (CRT).
    res, mod = [1], 2
    for p in WHEEL:
        ok = dodges(p)
        res = [r + mod * t for t in range(p) for r in res if ok[(r + mod * t) % p]]
        mod *= p
    res = np.array(sorted(res), np.int64)
    print(f"wheel: {len(res)} allowed classes out of {mod:,} "
          f"({len(res) / mod:.3%} of all A survive primes up to {WHEEL[-1]})", flush=True)

    hard = [(p, dodges(p)) for p in HARD]
    score_primes = [p for p in small_primes(SCORE_P) if p > HARD[-1]]
    # exact factors for the primes already forced (every one of them is dodged: chi = -1)
    base = math.log(2) + sum(math.log(1 + 1 / (p - 1)) for p in WHEEL + HARD)
    tables = [(p, log_factor_table(p)) for p in score_primes]

    keep_a, keep_s = [], []
    scanned = survivors = 0
    j_max = A_MAX // mod + 1
    step = 1500
    for j0 in range(0, j_max, step):
        j = np.arange(j0, min(j0 + step, j_max), dtype=np.int64)
        a = (res[None, :] + mod * j[:, None]).ravel()
        a = a[a <= A_MAX]
        scanned += len(a)
        for p, ok in hard:
            a = a[ok[a % p]]
        survivors += len(a)
        s = np.full(len(a), base, np.float32)
        for p, tab in tables:
            s += tab[a % p]
        cut = np.partition(s, -REFINE_TOP)[-REFINE_TOP] if len(s) > REFINE_TOP else -np.inf
        m = s >= cut
        keep_a.append(a[m])
        keep_s.append(s[m])
    a = np.concatenate(keep_a)
    s = np.concatenate(keep_s)
    top = np.argsort(s)[::-1][:REFINE_TOP]
    a, s = a[top], s[top]
    print(f"stage 1+2: {scanned:,} wheel candidates up to {A_MAX:.0e}, {survivors:,} dodge every prime "
          f"up to {HARD[-1]}, scored in {time.perf_counter() - t0:.0f}s", flush=True)

    # Stage 3: refine the best with many more primes.
    t1 = time.perf_counter()
    s64 = s.astype(np.float64)
    for p in small_primes(REFINE_P):
        if p < SCORE_P:
            continue
        s64 += log_factor_table(p)[a % p]
    order = np.argsort(s64)[::-1]
    a, c_est = a[order], np.exp(s64[order])
    print(f"refined top {REFINE_TOP} with primes below {REFINE_P:,} in {time.perf_counter() - t1:.0f}s",
          flush=True)

    all_p = small_primes(REFINE_P)
    chosen = [(int(x), float(c), "found") for x, c in zip(a[:TOP], c_est[:TOP])]
    chosen.append((41, score_exact(41, all_p), "Euler"))
    rng = random.Random(20261201)
    while len(chosen) < TOP + 1 + CONTROLS:
        x = rng.randrange(1, A_MAX, 2)
        chosen.append((x, score_exact(x, all_p), "random"))

    # Held-back check: count real primes.
    t2 = time.perf_counter()
    with Pool() as pool:
        got = {r[0]: r[1:] for r in pool.imap_unordered(check, [c[0] for c in chosen])}
    print(f"held-back check ({len(chosen)} formulas x {N_CHECK:,} values): "
          f"{time.perf_counter() - t2:.0f}s", flush=True)

    table = []
    for x, c, kind in chosen:
        count, expected, run = got[x]
        table.append({"A": x, "kind": kind, "score": c, "primes": count,
                      "richness": count / expected, "first_run": run})
    euler = next(r for r in table if r["kind"] == "Euler")
    rho = float(np.corrcoef(ranks([r["score"] for r in table]),
                            ranks([r["richness"] for r in table]))[0, 1])
    found = [r for r in table if r["kind"] == "found"]
    best = max(found, key=lambda r: r["richness"])
    a_pass = rho > 0.5
    b_pass = best["richness"] > euler["richness"]
    # `score` and `richness` compare against random integers of the same size.
    # The published Hardy-Littlewood constant C compares against 1/ln(n), which is
    # exactly half of that (Euler: 6.64 here, 3.32 published). The record is in C.
    best_c = max(r["score"] for r in found) / 2
    c_pass = best_c > 5.37

    summary = {"A_max": A_MAX, "candidates_scanned": scanned, "survivors": survivors,
               "n_check": N_CHECK, "table": table,
               "2A": {"spearman": rho, "pass": bool(a_pass)},
               "2B": {"best_A": best["A"], "best_richness": best["richness"],
                      "euler_richness": euler["richness"], "pass": bool(b_pass)},
               "2C": {"best_published_scale_C": best_c, "euler_published_scale_C": euler["score"] / 2,
                      "pass": bool(c_pass)},
               "seconds": time.perf_counter() - t0}
    with open(os.path.join(OUT, "quadratics_summary.json"), "w") as f:
        json.dump(summary, f, indent=2)

    print(f"\n  {'A':>12}  kind    score  primes(n<{N_CHECK:,})  richness  primes in a row from n=0")
    for r in sorted(table, key=lambda r: -r["richness"]):
        print(f"  {r['A']:>12,}  {r['kind']:<6} {r['score']:6.3f}  {r['primes']:>10,}      "
              f"{r['richness']:6.3f}    {r['first_run']}")
    print(f"2A  rank corr score vs richness {rho:.3f}  -> {'PASS' if a_pass else 'FAIL'}")
    print(f"2B  best found A={best['A']:,} richness {best['richness']:.3f} vs Euler "
          f"{euler['richness']:.3f}  -> {'PASS' if b_pass else 'FAIL'}")
    print(f"2C  best C on the published scale {best_c:.3f} (Euler {euler['score'] / 2:.3f}) "
          f"vs record ~5.37  -> {'PASS' if c_pass else 'FAIL'}")


if __name__ == "__main__":
    main()
