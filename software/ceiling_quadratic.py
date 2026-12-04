"""Round 59, idea 4: how high can C go at each size? A random model (CPU only).

Model: for A chosen at random with D digits, A mod p is uniform for each odd prime p, so the factor of
C at p is 1 + 1/(p-1) (dodged, chance (p-1)/2p), 1 - 1/(p-1) (split, same chance) or 1 (p divides 4A - 1,
chance 1/p), independently for different p. This is the standard random model for Euler products like
L(1, chi) (as in Granville and Soundararajan's work on the distribution of L(1, chi_d)); the primes are
not really independent, so this is a heuristic, and it is tested below on 2 to 12 digits, where our search
was complete.

log C is then a sum of many small independent terms. The chance that it exceeds s is estimated by the
saddlepoint method (Lugannani-Rice). With N = 4.5 * 10^(D-1) odd A of D digits, the largest C among them
has P(max <= s) = exp(-N * P(log C > s)); the median and the 10% and 90% points of that are reported.

  python software/ceiling_quadratic.py      -> results/quadratic_ceiling.json and a printed table
"""
import json
import math
import os

import numpy as np

SQ2PI = math.sqrt(2 * math.pi)


def brentq(f, a, b, tol=1e-12):
    """Root of an increasing or decreasing f on [a, b] by bisection (no extra packages)."""
    fa = f(a)
    for _ in range(200):
        c = 0.5 * (a + b)
        fc = f(c)
        if (fc > 0) == (fa > 0):
            a, fa = c, fc
        else:
            b = c
        if b - a < tol * max(1.0, abs(c)):
            break
    return 0.5 * (a + b)


def log_phi(w):
    return -0.5 * w * w - math.log(SQ2PI)


def mills(w):
    """Q(w)/phi(w), the normal upper tail over the density."""
    if w > 20:                                   # asymptotic series (erfc underflows further out)
        return 1 / w - 1 / w ** 3 + 3 / w ** 5 - 15 / w ** 7
    return 0.5 * math.erfc(w / math.sqrt(2)) / math.exp(log_phi(w))

import _paths

ROOT = _paths.ROOT


def odd_primes(n):
    s = np.ones(n + 1, bool)
    s[:2] = False
    s[4::2] = False
    for i in range(3, int(n ** 0.5) + 1, 2):
        if s[i]:
            s[i * i::2 * i] = False
    return np.nonzero(s)[0][1:].astype(np.float64)


P = odd_primes(10 ** 8)
UP = np.log1p(1 / (P - 1))                 # dodged
DN = np.log1p(-1 / (P - 1))                # split (p = 3 gives log 1/2)
W1 = (P - 1) / (2 * P)                     # chance of each
W0 = 1 / P                                 # p divides 4A - 1


LW1, LW0 = np.log(W1), np.log(W0)


def cgf(lam):
    """K(lam) = log E exp(lam * log C), with its first two derivatives (computed in logs, no overflow)."""
    t1, t2 = LW1 + lam * UP, LW1 + lam * DN
    m = np.maximum(np.maximum(t1, t2), LW0)
    e1, e2, e0 = np.exp(t1 - m), np.exp(t2 - m), np.exp(LW0 - m)
    z = e1 + e2 + e0
    w1, w2 = e1 / z, e2 / z
    mean_p = w1 * UP + w2 * DN
    k = (m + np.log(z)).sum()
    k1 = mean_p.sum()
    k2 = (w1 * UP * UP + w2 * DN * DN - mean_p ** 2).sum()
    return k, k1, k2


def tail_at(lam):
    """(s, log P(log C > s)) at saddlepoint lam, where s = K'(lam). Lugannani-Rice:
    P = Q(w) + phi(w) (1/u - 1/w)."""
    k, s, k2 = cgf(lam)
    w = math.sqrt(max(2 * (lam * s - k), 1e-300))
    u = lam * math.sqrt(k2)
    return s, float(log_phi(w) + math.log(mills(w) + 1 / u - 1 / w))


def table():
    """s and log tail on a grid of saddlepoints; both are monotone in lam, so the grid can be interpolated."""
    lams = np.geomspace(0.05, 200000, 1400)
    rows = [tail_at(x) for x in lams]
    return np.array([r[0] for r in rows]), np.array([r[1] for r in rows])


S_GRID, T_GRID = None, None


def max_quantile(N, q):
    """s with P(max of N <= s) = q, i.e. N * P(log C > s) = -ln q."""
    target = math.log(-math.log(q)) - math.log(N)
    assert T_GRID[-1] < target < T_GRID[0], "outside the grid"
    return float(np.interp(-target, -T_GRID, S_GRID))      # T_GRID falls as lam rises


def main():
    global S_GRID, T_GRID
    S_GRID, T_GRID = table()
    out = {}
    for D in range(2, 201):
        N = 4.5 * 10 ** (D - 1)
        row = {q: math.exp(max_quantile(N, p)) for q, p in (("p10", 0.1), ("median", 0.5), ("p90", 0.9))}
        out[str(D)] = row
        if D <= 14 or D % 10 == 0:
            print(f"{D:>3} digits: median best {row['median']:.4f}  (10% {row['p10']:.4f}, 90% {row['p90']:.4f})", flush=True)
    path = os.path.join(ROOT, "results", "quadratic_ceiling.json")
    with open(path, "w", encoding="utf-8") as f:
        json.dump({"model": "random independent residues, saddlepoint tail, N = 4.5e(D-1) odd A",
                   "primes_to": 10 ** 8, "sizes": out}, f, indent=1)
    print("wrote", path)


if __name__ == "__main__":
    main()
