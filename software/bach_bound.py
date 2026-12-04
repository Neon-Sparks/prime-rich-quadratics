"""Round 19, test 28: an interval for C(D) of n^2 + n + A from the primes below 2T, valid under ERH.

Source: H. te Riele and H. C. Williams, "New computations concerning the Cohen-Lenstra heuristics",
Experimental Math. 12 (2003) 99-113, section 3 ("A modification of Bach's result"), formula (3-2):

    | log L(1, chi) - sum_{i<T} a_i log B(T + i, chi) |  <  A(T, m) = c(m) G(T) + H(T)        (under ERH)

for a non-principal character chi modulo m, where B(x, chi) = prod_{q < x} q / (q - chi(q)),
a_i = (T + i) log(T + i) / S(T), S(T) = sum_{i<T} (T + i) log(T + i), c(m) = (2/3)(log m + 5/3),
and G, H are the expressions on p. 105 of that paper (functions G and H below).

For odd A > 0 and D = 1 - 4A:  C(D) = (2/3) / L(1, chi_D) * prod_{p odd} (1 - chi/(p-1)) / (1 - chi/p).
The last product converges like sum 1/p^2 and is taken over the same primes.

  python software/bach_bound.py            test 28; writes results/bach_bound.json
"""
import json
import math
import os
import sys
import time

import numpy as np

import _paths
import cupy as cp

OUT = os.path.join(_paths.ROOT, "results")
CONST_C = 1.25506
LAM = 2 * (2 ** 1.5 - 1) / 3

KERNEL = r'''
typedef unsigned int u32;
typedef unsigned long long u64;
// chi(p) = Legendre symbol of D modulo the odd prime p, where |D| is given as 32-bit limbs, top limb first
extern "C" __global__ void chi(const u32* ps, int count, const u32* limbs, int nl, int negative, signed char* out) {
    int i = blockIdx.x * blockDim.x + threadIdx.x;
    if (i >= count) return;
    u64 p = ps[i], r = 0;
    for (int k = 0; k < nl; k++) r = ((r << 32) | limbs[k]) % p;
    if (negative && r) r = p - r;
    if (r == 0) { out[i] = 0; return; }
    u64 e = (p - 1) >> 1, x = r, acc = 1;
    while (e) { if (e & 1ULL) acc = acc * x % p; x = x * x % p; e >>= 1; }
    out[i] = (acc == 1ULL) ? 1 : -1;
}
'''
_k = None

_primes = {}


def primes_upto(limit):
    """Odd primes up to limit as uint32, from a segmented sieve; cached in results/."""
    limit = int(limit)
    if limit in _primes:
        return _primes[limit]
    path = os.path.join(OUT, f"primes_to_{limit}.npy")
    if os.path.exists(path):
        _primes[limit] = np.load(path)
        return _primes[limit]
    root = math.isqrt(limit)
    small = np.ones(root + 1, bool)
    small[:2] = False
    for p in range(2, math.isqrt(root) + 1):
        if small[p]:
            small[p * p::p] = False
    base = np.nonzero(small)[0][1:]
    out = [base.astype(np.uint32)]
    seg = 1 << 25
    lo = root + 1 if (root + 1) % 2 else root + 2
    while lo <= limit:
        size = min(seg, (limit - lo) // 2 + 1)
        mark = np.ones(size, bool)
        for p in base.tolist():
            start = max(p * p, (lo + p - 1) // p * p)
            if start % 2 == 0:
                start += p
            mark[(start - lo) // 2::p] = False
        out.append((lo + 2 * np.nonzero(mark)[0]).astype(np.uint32))
        lo += 2 * size
    res = np.concatenate(out)
    np.save(path, res)
    _primes[limit] = res
    return res


def U(x):
    return 0.5 * ((2 * x - 1) ** 2 * (math.log(2 * x - 1) - 0.5) - x * x * (math.log(x) - 0.5))


def G(x):
    L = math.log(x)
    return (x ** 1.5 / U(x) * (1 + 2 ** 1.5 + 5 * LAM + 7 * LAM / L + 4 * LAM / L ** 2)
            + 12 / (x * L) + 8 / (x * L ** 2) + 4 / (x * L ** 3) + 12 / (x * x * L) + 15 / (2 * x * x * L ** 2) + 3 / (x * x * L ** 3))


def H(x):
    L = math.log(x)
    return (4 * CONST_C * LAM * x ** 1.5 / U(x) + 3 * CONST_C / (math.log(2) * x ** (2 / 3)) + 6 / x + (10 + 2 * math.log(2)) / (x * L)
            + 6 / (x * L ** 2) + 2 / (x * L ** 3) + 4 / (x * x * L) + 5 / (2 * x * x * L ** 2) + 1 / (x * x * L ** 3))


def bound(T, m):
    return (2 / 3) * (math.log(m) + 5 / 3) * G(T) + H(T)


def chi_values(primes_gpu, D):
    global _k
    if _k is None:
        _k = cp.RawKernel(KERNEL, "chi")
    m = abs(D)
    limbs = []
    while m:
        limbs.append(m & 0xFFFFFFFF)
        m >>= 32
    limbs = cp.asarray(np.array(limbs[::-1], np.uint32))
    out = cp.empty(len(primes_gpu), cp.int8)
    n = len(primes_gpu)
    _k(((n + 255) // 256,), (256,), (primes_gpu, np.int32(n), limbs, np.int32(len(limbs)), np.int32(D < 0), out))
    return cp.asnumpy(out)


class Weights:
    """For a prime q with T <= q < 2T, the weight of its term is 1 - F(q - T)/S, F(j) = sum_{i<=j} (T+i) log(T+i)."""

    def __init__(self, T, primes):
        self.T = T
        self.split = int(np.searchsorted(primes, T))                # primes[:split] < T
        upper = primes[self.split:].astype(np.int64) - T            # indices j = q - T, increasing
        F = np.empty(len(upper))
        running, step, pos = 0.0, 10 ** 7, 0
        for c0 in range(0, T, step):
            i = np.arange(c0, min(c0 + step, T), dtype=np.float64) + T
            cs = np.cumsum(i * np.log(i)) + running
            end = int(np.searchsorted(upper, c0 + len(i)))
            F[pos:end] = cs[upper[pos:end] - c0]
            pos, running = end, float(cs[-1])
        self.S = running
        self.w_upper = 1.0 - F / self.S


def interval(A, T, primes, primes_gpu, weights):
    D = 1 - 4 * A
    chi = chi_values(primes_gpu, D).astype(np.float64)
    q = primes.astype(np.float64)
    term = np.log(q / (q - chi))                                    # log of one factor of L(1, chi)
    chi2 = 0 if D % 2 == 0 else (1 if D % 8 == 1 else -1)           # Kronecker symbol at 2
    est = math.log(2 / (2 - chi2)) + float(term[:weights.split].sum()) + float((term[weights.split:] * weights.w_upper).sum())
    corr = float(np.log((1 - chi / (q - 1)) / (1 - chi / q)).sum())  # product over odd primes, converges like 1/p^2
    log_c = math.log(2 / 3) + corr - est
    a = bound(T, abs(D))
    plain = math.exp(float(np.log(1 - chi / (q - 1)).sum()))        # the ordinary truncated product, for comparison
    return {"A": str(A), "digits_of_A": len(str(A)), "C_estimate": math.exp(log_c), "bound_on_log": a,
            "C_low": math.exp(log_c - a), "C_high": math.exp(log_c + a), "plain_product": plain}


def main():
    t0 = time.perf_counter()
    table = [((100, 9999999937), 3.5820), ((1000, 9999999937), 0.6450), ((5000, 9999999937), 0.2224), ((1000, 199999999949), 0.7136)]
    ok_i = True
    for (T, p), want in table:
        got = bound(T, p)
        ok_i &= abs(got - want) < 5e-5
        print(f"28A(i)  A({T}, {p}) = {got:.4f}   (paper: {want:.4f})", flush=True)
    T = 5 * 10 ** 8
    primes = primes_upto(10 ** 9)
    primes = primes[primes < 2 * T]
    primes_gpu = cp.asarray(primes)
    weights = Weights(T, primes)
    print(f"        T = {T:,}: {len(primes):,} odd primes below 2T, {weights.split:,} of them below T ({time.perf_counter() - t0:.0f}s)", flush=True)
    known = [(41, 3.3197732), (132874279528931, 5.0870883), (3399714628553118047, 5.3670819), (7973353767905339111, 5.4415815)]
    rows, ok_ii = [], True
    for A, exact in known:
        r = interval(A, T, primes, primes_gpu, weights)
        r["exact_from_class_number"] = exact
        r["contains_exact"] = r["C_low"] <= exact <= r["C_high"]
        ok_ii &= r["contains_exact"]
        rows.append(r)
        print(f"28A(ii) A = {A}: interval [{r['C_low']:.6f}, {r['C_high']:.6f}], estimate {r['C_estimate']:.7f}, exact {exact} "
              f"-> {'inside' if r['contains_exact'] else 'OUTSIDE'}", flush=True)
    a69 = 103475563514804804043134778389755166858052043658154740914966895410781
    a182 = int(json.load(open(os.path.join(OUT, "gpu_forced401_seed0.json")))["candidates"][0]["A"])
    record = 5.65726388
    r69 = interval(a69, T, primes, primes_gpu, weights)
    r182 = interval(a182, T, primes, primes_gpu, weights)
    for name, r in (("69-digit", r69), ("182-digit", r182)):
        print(f"        {name} A: C between {r['C_low']:.5f} and {r['C_high']:.5f} under ERH (estimate {r['C_estimate']:.5f}, "
              f"plain product {r['plain_product']:.5f}, half-width {100 * r['bound_on_log']:.3f}%)", flush=True)
    ok_a = ok_i and ok_ii
    ok_b = r69["C_low"] > record
    print(f"28A  bound formula reproduces the paper's table and the intervals contain the exact values -> {'PASS' if ok_a else 'FAIL'}")
    print(f"28B  whole interval for the 69-digit formula above {record} -> {'PASS' if ok_b else 'FAIL'}")
    with open(os.path.join(OUT, "bach_bound.json"), "w") as fh:
        json.dump({"T": T, "primes_used": len(primes), "known": rows, "a69": r69, "a182": r182, "record": record,
                   "28A": bool(ok_a), "28B": bool(ok_b), "seconds": time.perf_counter() - t0}, fh, indent=2)


if __name__ == "__main__":
    main()
