"""GPU search for prime-rich quadratics n^2 + n + A.

Two-sided pattern intersection ("doubly-focused enumeration") + 64-at-a-time bit patterns.
Candidates are A = A0 + L*t. With L = 1 this is a plain sweep of every A below a bound
(round 2). With L = a primorial and A0 chosen to dodge every prime dividing L, the search
runs over t and every candidate dodges those primes for free (round 3).
Pass/fail criteria are fixed in TESTS.md.

  python software/gpu_quadratics.py selftest             correctness checks
  python software/gpu_quadratics.py run 47               every A below 47# = 6.1e17
  python software/gpu_quadratics.py run 53               every A below 53# = 3.26e19
  python software/gpu_quadratics.py forced P0 MINUTES [SEED] [N_OUTER]
        force every prime <= P0, search t for MINUTES minutes
"""
import itertools
import json
import math
import os
import random
import sys
import time
import warnings
from multiprocessing import Pool

import numpy as np

warnings.filterwarnings("ignore", message="CUDA path could not be detected")
import cupy as cp  # noqa: E402

import _paths  # noqa: E402
from quadratics import dodges, log_factor_table, small_primes  # noqa: E402

OUT = os.path.join(_paths.ROOT, "results")
SCORE_P = 3000
KNOWN = {41: "Euler 1772", 132874279528931: "Fung & Williams 1990",
         3399714628553118047: "Jacobson & Williams 2003"}
P29 = [2, 3, 5, 7, 11, 13, 17, 19, 23, 29]
LEVELS = {
    "tiny": dict(g2=[2, 3, 5, 7], g1=[11, 13], mask_to=23),
    "small": dict(g2=[2, 3, 5, 7, 11, 13], g1=[17, 19, 23], mask_to=41),
    "47": dict(g2=P29, g1=[31, 37, 41, 43, 47], mask_to=139),
    "53": dict(g2=P29, g1=[31, 37, 41, 43, 47, 53], mask_to=139),
}

KERNELS = r'''
extern "C" __global__ void build_masks(const unsigned short* b, const unsigned char* allowed,
        const int* rowoff, const int* qs, int K, int n2, int W, long long total,
        unsigned long long* masks) {
    long long idx = (long long)blockIdx.x * blockDim.x + threadIdx.x;
    if (idx >= total) return;
    int row = (int)(idx / W), w = (int)(idx % W);
    int k = 0;
    while (k + 1 < K && rowoff[k + 1] <= row) k++;
    int a = row - rowoff[k], q = qs[k];
    const unsigned short* bk = b + (long long)k * n2;
    const unsigned char* al = allowed + rowoff[k];
    unsigned long long v = 0;
    int j0 = w * 64;
    for (int bit = 0; bit < 64; bit++) {
        int j = j0 + bit;
        if (j >= n2) break;
        int r = a + bk[j];
        if (r >= q) r -= q;
        if (al[r]) v |= 1ULL << bit;
    }
    masks[idx] = v;
}

// One thread per (class of group 1, 64 classes of group 2).
extern "C" __global__ void sieve(const unsigned long long* masks, const int* rowoff, const int* qs,
        const int* Mq, const unsigned short* a1, const int* thr, int K, int W, long long total,
        unsigned int* counter, unsigned int cap, int* out_i, int* out_j) {
    long long idx = (long long)blockIdx.x * blockDim.x + threadIdx.x;
    if (idx >= total) return;
    int i = (int)(idx / W), w = (int)(idx % W);
    int t = thr[i], tw = t >> 6;
    const unsigned short* a = a1 + (long long)i * K;
    unsigned long long v = ~0ULL;
    if (w < tw) {
        for (int k = 0; k < K; k++) {
            v &= masks[(long long)(rowoff[k] + a[k]) * W + w];
            if (!v) return;
        }
    } else if (w > tw) {
        for (int k = 0; k < K; k++) {
            int r = (int)a[k] - Mq[k];
            if (r < 0) r += qs[k];
            v &= masks[(long long)(rowoff[k] + r) * W + w];
            if (!v) return;
        }
    } else {
        unsigned long long low = (1ULL << (t & 63)) - 1ULL;
        for (int k = 0; k < K; k++) {
            int r = (int)a[k] - Mq[k];
            if (r < 0) r += qs[k];
            unsigned long long x = masks[(long long)(rowoff[k] + a[k]) * W + w];
            unsigned long long y = masks[(long long)(rowoff[k] + r) * W + w];
            v &= (x & low) | (y & ~low);
            if (!v) return;
        }
    }
    unsigned int n = (unsigned int)__popcll(v);
    unsigned int pos = atomicAdd(counter, n);
    while (v) {
        int bit = __ffsll((long long)v) - 1;
        v &= v - 1;
        if (pos < cap) { out_i[pos] = i; out_j[pos] = w * 64 + bit; }
        pos++;
    }
}

// tab is indexed by t mod p, so the affine map A = A0 + L*t is already folded in.
extern "C" __global__ void score(const int* out_i, const int* out_j, const long long* u1,
        const long long* u2, const int* thr, const int* sp, const int* c32, const int* m1p,
        const int* m2p, const int* Mp, const int* toff, const float* tab, int nsp, float base,
        int n, float* out) {
    int s = blockIdx.x * blockDim.x + threadIdx.x;
    if (s >= n) return;
    int i = out_i[s], j = out_j[s];
    unsigned long long U1 = (unsigned long long)u1[i], U2 = (unsigned long long)u2[j];
    unsigned int l1 = (unsigned int)U1, h1 = (unsigned int)(U1 >> 32);
    unsigned int l2 = (unsigned int)U2, h2 = (unsigned int)(U2 >> 32);
    int wrap = j >= thr[i];
    float acc = base;
    for (int k = 0; k < nsp; k++) {
        unsigned int p = (unsigned int)sp[k];
        unsigned int r1 = (l1 % p + (h1 % p) * (unsigned int)c32[k]) % p;
        unsigned int r2 = (l2 % p + (h2 % p) * (unsigned int)c32[k]) % p;
        unsigned int a = (r1 * (unsigned int)m2p[k] + r2 * (unsigned int)m1p[k]
                          + (wrap ? p - (unsigned int)Mp[k] : 0u)) % p;
        acc += tab[toff[k] + a];
    }
    out[s] = acc;
}

// Sum of log(1 - chi(p)/(p-1)) over a chunk of primes, chi by Euler's criterion. p < 2^27.
extern "C" __global__ void chisum(const long long* u1, const long long* u2, const unsigned char* wrap,
        const unsigned int* ps, const unsigned int* m1p, const unsigned int* m2p,
        const unsigned int* Mp, const unsigned int* A0p, const unsigned int* Lp,
        int ncand, int nchunk, int chunk, int nprimes, double* out) {
    long long t = (long long)blockIdx.x * blockDim.x + threadIdx.x;
    if (t >= (long long)ncand * nchunk) return;
    int c = (int)(t / nchunk), ch = (int)(t % nchunk);
    unsigned long long U1 = (unsigned long long)u1[c], U2 = (unsigned long long)u2[c];
    int wr = wrap[c];
    double acc = 0.0;
    int end = (ch + 1) * chunk;
    if (end > nprimes) end = nprimes;
    for (int k = ch * chunk; k < end; k++) {
        unsigned long long p = ps[k];
        unsigned long long tm = ((U1 % p) * m2p[k] + (U2 % p) * m1p[k] + (wr ? p - Mp[k] : 0ULL)) % p;
        unsigned long long a = (A0p[k] + (unsigned long long)Lp[k] * tm) % p;
        unsigned long long d = (1ULL + 4ULL * (p - a)) % p;
        int chi = 0;
        if (d) {
            unsigned long long e = (p - 1) >> 1, x = d, r = 1;
            while (e) { if (e & 1) r = r * x % p; x = x * x % p; e >>= 1; }
            chi = (r == 1) ? 1 : -1;
        }
        acc += log1p(-(double)chi / (double)(p - 1));
    }
    out[t] = acc;
}
'''
_mod = cp.RawModule(code=KERNELS)      # compiled on first use, so worker processes never touch the GPU
_fn = {}


def _kernel(name):
    def call(*args):
        if name not in _fn:
            _fn[name] = _mod.get_function(name)
        return _fn[name](*args)
    return call


K_BUILD, K_SIEVE, K_SCORE, K_CHISUM = (_kernel(n) for n in ("build_masks", "sieve", "score", "chisum"))


def grid(total, block=256):
    return ((int(total) + block - 1) // block,), (block,)


def prod(xs):
    out = 1
    for x in xs:
        out *= x
    return out


def big_mod(value, primes):
    """value mod p for a Python int of any size and a uint32 array of primes (< 2^27)."""
    p = primes.astype(np.uint64)
    acc = np.zeros(len(p), np.uint64)
    power = np.ones(len(p), np.uint64)
    two32 = np.uint64(2 ** 32) % p
    v = int(value)
    while v:
        acc = (acc + np.uint64(v & 0xFFFFFFFF) % p * power) % p
        power = power * two32 % p
        v >>= 32
    return acc.astype(np.uint32)


class Search:
    def __init__(self, g1, g2, masks, forced=(), g1_outer=(), seed=0, label=""):
        self.label = label
        self.g1, self.g2, self.g1_outer = list(g1), list(g2), list(g1_outer)
        self.qs, self.forced = list(masks), list(forced)
        self.L = prod(self.forced)
        self.A0 = 0
        rng = random.Random(seed)
        mod = 1
        for p in self.forced:                     # one dodging residue per forced prime, glued by CRT
            r = rng.choice([a for a in range(p) if self.dodge_a(p)[a]])
            self.A0 += mod * ((r - self.A0) * pow(mod, -1, p) % p)
            mod *= p
        self.M1 = prod(self.g1 + self.g1_outer)
        self.M2 = prod(self.g2)
        self.M = self.M1 * self.M2
        assert self.M1 < 2 ** 62 and self.M2 < 2 ** 40
        top = max(self.forced + self.g1 + self.g1_outer + self.g2 + self.qs)
        assert self.qs[-1] == top and top < 65536
        self.sp = self.scoring_primes(top)
        done = self.forced + self.g1 + self.g1_outer + self.g2 + self.qs    # every one of these is dodged
        self.base = sum(math.log(p / (p - 1)) for p in done)

        t0 = time.perf_counter()
        self.u1_base = self.classes(self.g1, self.M1, self.M2)
        self.outer = self.classes(self.g1_outer, self.M1, self.M2) if self.g1_outer else np.zeros(1, np.int64)
        self.u2 = self.classes(self.g2, self.M2, self.M1)
        self.n_in, self.n2 = len(self.u1_base), len(self.u2)
        self.n1 = self.n_in * len(self.outer)
        self.pairings = self.n1 * self.n2
        self.W = (self.n2 + 63) // 64
        self.setup_s = time.perf_counter() - t0

        self.d_base, self.d_u2 = cp.asarray(self.u1_base), cp.asarray(self.u2)
        K = len(self.qs)
        qs = np.array(self.qs, np.int64)
        self.rowoff = np.concatenate([[0], np.cumsum(qs)[:-1]]).astype(np.int32)
        rows = int(qs.sum())
        self.d_qs = cp.asarray(qs.astype(np.int32))
        self.d_q64 = cp.asarray(qs)
        self.d_rowoff = cp.asarray(self.rowoff)
        self.d_Mq = cp.asarray(np.array([self.M % q for q in self.qs], np.int32))
        self.m2q = cp.asarray(np.array([self.M2 % q for q in self.qs], np.int64))
        m1q = cp.asarray(np.array([self.M1 % q for q in self.qs], np.int64))
        b = ((self.d_u2[None, :] % self.d_q64[:, None]) * m1q[:, None] % self.d_q64[:, None]).astype(cp.uint16)
        allowed = cp.asarray(np.concatenate([self.ok(q) for q in self.qs]).astype(np.uint8))
        self.masks = cp.zeros(rows * self.W, cp.uint64)
        total = rows * self.W
        K_BUILD(*grid(total), (b, allowed, self.d_rowoff, self.d_qs, np.int32(K), np.int32(self.n2),
                               np.int32(self.W), np.int64(total), self.masks))
        del b

        sp = np.array(self.sp, np.int64)
        self.d_sp = cp.asarray(sp.astype(np.int32))
        self.d_c32 = cp.asarray((2 ** 32 % sp).astype(np.int32))
        self.d_m1p = cp.asarray(np.array([self.M1 % p for p in self.sp], np.int32))
        self.d_m2p = cp.asarray(np.array([self.M2 % p for p in self.sp], np.int32))
        self.d_Mp = cp.asarray(np.array([self.M % p for p in self.sp], np.int32))
        self.d_toff = cp.asarray(np.concatenate([[0], np.cumsum(sp)[:-1]]).astype(np.int32))
        self.d_tab = cp.asarray(np.concatenate(
            [self.logtab_a(p)[self.a_of_t(p)] for p in self.sp]))

    def scoring_primes(self, top):
        """Primes scored by table after the hard filters. Default: everything above the last filter prime."""
        return [p for p in small_primes(max(SCORE_P, top + 200)) if p > top]

    # The two tables below define the family. Subclasses override them (see gpu_families.py).
    def dodge_a(self, p):
        """Boolean table over A mod p: the formula has no root mod p."""
        return dodges(p)

    def logtab_a(self, p):
        """float32 table over A mod p: log of the local factor (1 - w/p)/(1 - 1/p)."""
        return log_factor_table(p)

    def a_of_t(self, p):
        """A mod p for each t mod p."""
        return (self.A0 % p + (self.L % p) * np.arange(p, dtype=np.int64)) % p

    def ok(self, p):
        """Boolean table over t mod p: does A = A0 + L*t dodge p?"""
        return self.dodge_a(p)[self.a_of_t(p)]

    def classes(self, group, m_this, m_other):
        """All u with t = m_other*u (mod m_this) dodging every prime in `group`. Sorted int64."""
        inv_other = pow(m_other, -1, m_this)
        res = np.zeros(1, np.int64)
        for p in group:
            ok = np.nonzero(self.ok(p))[0]
            e = (m_this // p) * pow(m_this // p, -1, p)
            c = np.array([(int(a) * e * inv_other) % m_this for a in ok], np.int64)
            res = (res[:, None] + c[None, :]).ravel() % m_this
        return np.sort(res)

    def thresholds(self, u1b):
        """Index into u2 from which M2*u1 + M1*u2 >= M (the sum wraps past M). Exact."""
        x = (self.M1 - u1b)
        q0 = cp.floor(x.astype(cp.float64) * (float(self.M2) / float(self.M1))).astype(cp.int64)
        r = (x.astype(cp.uint64) * cp.uint64(self.M2)
             - q0.astype(cp.uint64) * cp.uint64(self.M1)).view(cp.int64)   # exact: wraps mod 2^64
        q0 = q0 - (r < 0).astype(cp.int64) + (r >= self.M1).astype(cp.int64)
        return cp.searchsorted(self.d_u2, q0 + 1, side="left").astype(cp.int32)

    def value(self, u1, u2, wrap):
        t = self.M2 * int(u1) + self.M1 * int(u2) - (self.M if wrap else 0)
        return self.A0 + self.L * t

    def split(self, a):
        """(u1, u2, wrap) for an A on this search's progression."""
        t, rem = divmod(a - self.A0, self.L)
        assert rem == 0 and 0 <= t < self.M, "A is not on this progression"
        u1 = (t % self.M1) * pow(self.M2, -1, self.M1) % self.M1
        u2 = (t % self.M2) * pow(self.M1, -1, self.M2) % self.M2
        return u1, u2, int(self.M2 * u1 + self.M1 * u2 >= self.M)

    def run(self, keep_top=300, keep_all=False, progress=True, cap=1 << 23, minutes=None):
        K, W = len(self.qs), self.W
        batch = max(1, min(self.n_in, (1 << 30) // W, 1 << 20, getattr(self, "batch_limit", 1 << 30)))
        counter = cp.zeros(1, cp.uint32)
        out_i, out_j = cp.empty(cap, cp.int32), cp.empty(cap, cp.int32)
        scores = cp.empty(cap, cp.float32)
        keep, kept = [], 0
        survivors = done_pairs = 0
        t0 = last = time.perf_counter()
        self.complete = True
        for oi, c in enumerate(self.outer):
            if minutes is not None and time.perf_counter() - t0 > minutes * 60:
                self.complete = False
                break
            for start in range(0, self.n_in, batch):
                u1b = (self.d_base[start:start + batch] + int(c)) % self.M1
                thrb = self.thresholds(u1b)
                n = len(u1b)
                a1 = ((u1b[:, None] % self.d_q64[None, :]) * self.m2q[None, :]
                      % self.d_q64[None, :]).astype(cp.uint16)
                counter[0] = 0
                total = n * W
                K_SIEVE(*grid(total), (self.masks, self.d_rowoff, self.d_qs, self.d_Mq, a1, thrb,
                                       np.int32(K), np.int32(W), np.int64(total), counter,
                                       np.uint32(cap), out_i, out_j))
                ns = int(counter[0])
                if ns > cap:
                    raise RuntimeError(f"survivor buffer too small: {ns} > {cap}")
                survivors += ns
                done_pairs += n * self.n2
                if ns:
                    K_SCORE(*grid(ns), (out_i, out_j, u1b, self.d_u2, thrb, self.d_sp, self.d_c32,
                                        self.d_m1p, self.d_m2p, self.d_Mp, self.d_toff, self.d_tab,
                                        np.int32(len(self.sp)), np.float32(self.base), np.int32(ns),
                                        scores))
                    sc = scores[:ns]
                    if keep_all or ns <= keep_top:
                        sel = cp.arange(ns)
                    else:
                        sel = cp.argpartition(sc, ns - keep_top)[ns - keep_top:]
                    ii, jj = out_i[sel], out_j[sel]
                    keep.append((cp.asnumpy(u1b[ii]), cp.asnumpy(self.d_u2[jj]),
                                 cp.asnumpy(jj >= thrb[ii]).astype(np.uint8), cp.asnumpy(sc[sel])))
                    kept += len(ii)
                    if not keep_all and kept > 3_000_000:      # prune to the best 300,000
                        cols = [np.concatenate(col) for col in zip(*keep)]
                        best = np.argsort(cols[3])[::-1][:300_000]
                        keep, kept = [tuple(col[best] for col in cols)], 300_000
                now = time.perf_counter()
                if progress and now - last > 20:
                    last = now
                    frac = done_pairs / self.pairings
                    print(f"  {frac:7.2%} of pairings  {survivors:,} survivors  {now - t0:.0f}s"
                          + ("" if minutes else f"  (est. total {(now - t0) / frac:.0f}s)"), flush=True)
        self.sieve_s = time.perf_counter() - t0
        self.survivors, self.done_pairs = survivors, done_pairs
        if not keep:
            z = np.zeros(0, np.int64)
            return z, z, np.zeros(0, np.uint8), np.zeros(0, np.float32)
        return tuple(np.concatenate(col) for col in zip(*keep))

    def chi_logsum(self, u1, u2, wrap, primes, chunk=512):
        """Sum over `primes` (uint32 array, all < 2^27) of log(1 - chi/(p-1)) for each candidate."""
        ncand = len(u1)
        d_ps = cp.asarray(primes.astype(np.uint32))
        m1, m2 = big_mod(self.M1, primes), big_mod(self.M2, primes)
        mm = (m1.astype(np.uint64) * m2.astype(np.uint64) % primes.astype(np.uint64)).astype(np.uint32)
        args = [cp.asarray(x) for x in (m1, m2, mm, big_mod(self.A0, primes), big_mod(self.L, primes))]
        nchunk = (len(primes) + chunk - 1) // chunk
        u1, u2, wrap = np.asarray(u1, np.int64), np.asarray(u2, np.int64), np.asarray(wrap, np.uint8)
        step = max(1, int(1.5e8) // max(1, len(primes)))   # keep each GPU launch short
        res = np.empty(ncand)
        for lo in range(0, ncand, step):
            n = min(step, ncand - lo)
            out = cp.zeros(n * nchunk, cp.float64)
            K_CHISUM(*grid(n * nchunk, 128), (
                cp.asarray(u1[lo:lo + n]), cp.asarray(u2[lo:lo + n]), cp.asarray(wrap[lo:lo + n]),
                d_ps, *args,
                np.int32(n), np.int32(nchunk), np.int32(chunk), np.int32(len(primes)), out))
            res[lo:lo + n] = cp.asnumpy(out.reshape(n, nchunk).sum(axis=1))
        return res


def level_search(level):
    cfg = LEVELS[level]
    top = max(cfg["g1"] + cfg["g2"])
    masks = [p for p in small_primes(cfg["mask_to"] + 1) if p > top]
    return Search(cfg["g1"], cfg["g2"], masks, label=f"level{level}")


def forced_search(p0, seed=0, n_outer=2, n_g2=None, n_inner=3, n_masks=22):
    if n_g2 is None:
        n_g2 = 3 if p0 < 250 else 2      # keeps the bit-pattern table within GPU memory
    ps = small_primes(p0 + 4000)
    forced = [p for p in ps if p <= p0]
    rest = iter(p for p in ps if p > p0)
    take = lambda n: list(itertools.islice(rest, n))  # noqa: E731
    g2, g1, outer, masks = take(n_g2), take(n_inner), take(n_outer), take(n_masks)
    return Search(g1, g2, masks, forced=forced, g1_outer=outer, seed=seed,
                  label=f"forced{p0}_seed{seed}")


def primes_upto(limit):
    s = np.ones(limit + 1, bool)
    s[:2] = False
    s[4::2] = False
    for i in range(3, int(limit ** 0.5) + 1, 2):
        if s[i]:
            s[i * i::2 * i] = False
    return np.nonzero(s)[0].astype(np.uint32)


def chi_py(a, p):
    d = (1 - 4 * a) % p
    return 0 if d == 0 else (1 if pow(d, (p - 1) // 2, p) == 1 else -1)


MR12 = (2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37)   # exact below 3.3e24, probable-prime test above


def is_prime_big(n):
    if n < 2:
        return False
    for p in MR12:
        if n % p == 0:
            return n == p
    if pow(2, n - 1, n) != 1:
        return False
    d, s = n - 1, 0
    while d % 2 == 0:
        d //= 2
        s += 1
    for a in MR12:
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


def count_primes(job):
    a, n_max = job
    count, expected = 0, 0.0
    for n in range(n_max):
        v = n * n + n + a
        expected += 1 / math.log(v)
        if is_prime_big(v):
            count += 1
    return a, count, count / expected / 2     # published-scale empirical C


def c_values(search, cands, limits=(10 ** 6, 10 ** 7, 10 ** 8), primes=None):
    """Published-scale C = product over odd primes below each limit. cands = list of A."""
    primes = primes_upto(limits[-1]) if primes is None else primes
    odd = primes[1:]
    u1, u2, wrap = zip(*[search.split(a) for a in cands])
    out, lo, total = [], 0, np.zeros(len(cands))
    for lim in limits:
        hi = int(np.searchsorted(odd, lim))
        if hi > lo:
            total = total + search.chi_logsum(u1, u2, wrap, odd[lo:hi])
        out.append(np.exp(total))
        lo = hi
    return out


def brute(s):
    """Every A = A0 + L*t, 0 <= t < M, dodging all CRT and mask primes (plain numpy)."""
    t = np.arange(s.M, dtype=np.int64)
    for p in sorted(s.g1 + s.g1_outer + s.g2 + s.qs):
        t = t[s.ok(p)[t % p]]
    return [s.A0 + s.L * int(x) for x in t]


def selftest():
    ok = True
    cases = [("tiny", level_search("tiny")), ("small", level_search("small")),
             ("forced tiny", Search([17], [11, 13], [23, 29, 31], forced=[2, 3, 5, 7], g1_outer=[19], seed=1)),
             ("forced small", Search([17, 19], [11, 13], [31, 37], forced=[2, 3, 5, 7], g1_outer=[23, 29], seed=2))]
    for name, s in cases:
        u1, u2, wrap, sc = s.run(keep_all=True, progress=False)
        got = sorted(s.value(a, b, w) for a, b, w in zip(u1, u2, wrap))
        ref = brute(s)
        same = got == ref
        ok &= same
        print(f"[{name}] {s.pairings:,} pairings: GPU {len(got):,} survivors, brute force {len(ref):,} "
              f"-> {'identical' if same else 'MISMATCH'}")
        rng = np.random.default_rng(1)
        worst = 0.0
        for k in rng.choice(len(u1), size=min(200, len(u1)), replace=False):
            val = s.value(u1[k], u2[k], wrap[k])
            exact = s.base + sum(math.log(1 - chi_py(val, p) / (p - 1)) for p in s.sp)
            worst = max(worst, abs(exact - float(sc[k])))
        good = worst < 2e-4
        ok &= good
        print(f"[{name}] GPU score vs Python on a sample: worst log difference {worst:.1e} "
              f"-> {'ok' if good else 'MISMATCH'}")
        if s.L > 1:      # refined constant on the forced progression vs plain Python
            pr = primes_upto(200_000)[1:]
            val = s.value(u1[0], u2[0], wrap[0])
            gpu = float(np.exp(s.chi_logsum(u1[:1], u2[:1], wrap[:1], pr))[0])
            py = math.exp(sum(math.log1p(-chi_py(val, int(p)) / (int(p) - 1)) for p in pr))
            good = abs(gpu - py) < 1e-9 * py
            ok &= good
            print(f"[{name}] refined C on the progression, GPU {gpu:.9f} vs Python {py:.9f} "
                  f"-> {'ok' if good else 'MISMATCH'}")
    pr = primes_upto(10 ** 8)
    s47 = level_search("47")
    for a, pub in ((41, 3.3197732), (132874279528931, 5.0870883)):
        c6, c7, c8 = (float(x[0]) for x in c_values(s47, [a], primes=pr))
        good = abs(c8 - pub) / pub < 5e-4
        ok &= good
        print(f"A={a}: C to 1e6/1e7/1e8 = {c6:.5f} / {c7:.5f} / {c8:.5f}  published {pub} "
              f"-> {'ok' if good else 'MISMATCH'}")
    print("SELFTEST", "PASS" if ok else "FAIL")
    return ok


def report(s, kept, refine_top=20000, final_top=40, n_count=100_000, t_all=None, extra=None):
    u1, u2, wrap, sc = kept
    order = np.argsort(sc)[::-1]
    u1, u2, wrap, sc = u1[order], u2[order], wrap[order], sc[order]
    rediscovered = {}
    if s.L == 1:
        for a, name in KNOWN.items():
            if a < s.M and all(chi_py(a, p) == -1 for p in s.g1 + s.g2[1:] + s.qs):
                k1, k2, _ = s.split(a)
                hit = np.nonzero((u1 == k1) & (u2 == k2))[0]
                rediscovered[name] = int(hit[0]) + 1 if len(hit) else None
                print(f"known formula A={a:,} ({name}): "
                      + (f"found by the search, rank {hit[0] + 1:,} of {len(sc):,} kept by first-pass score"
                         if len(hit) else "NOT among the kept candidates"), flush=True)
    u1, u2, wrap, sc = u1[:refine_top], u2[:refine_top], wrap[:refine_top], sc[:refine_top]

    t1 = time.perf_counter()
    pr = primes_upto(10 ** 8)
    odd = pr[1:]
    i6, i7 = int(np.searchsorted(odd, 10 ** 6)), int(np.searchsorted(odd, 10 ** 7))
    log6 = s.chi_logsum(u1, u2, wrap, odd[:i6])
    top = np.argsort(log6)[::-1][:400]
    log7 = log6[top] + s.chi_logsum(u1[top], u2[top], wrap[top], odd[i6:i7])
    top2 = np.argsort(log7)[::-1][:final_top]
    sel = top[top2]
    log8 = log7[top2] + s.chi_logsum(u1[sel], u2[sel], wrap[sel], odd[i7:])
    print(f"refine: {time.perf_counter() - t1:.0f}s", flush=True)

    cands = []
    for k, idx in enumerate(sel):
        a = s.value(u1[idx], u2[idx], wrap[idx])
        first_bad = [int(p) for p in pr[1:400] if chi_py(a, int(p)) != -1][:6]
        cands.append({"A": a, "digits": len(str(a)), "C_1e6": float(np.exp(log6[idx])),
                      "C_1e7": float(np.exp(log7[top2[k]])), "C_1e8": float(np.exp(log8[k])),
                      "first_primes_not_dodged": first_bad, "known": KNOWN.get(a)})
    cands.sort(key=lambda c: -c["C_1e8"])
    with Pool() as pool:
        counts = {a: (c, emp) for a, c, emp in
                  pool.imap_unordered(count_primes, [(c["A"], n_count) for c in cands[:12]])}
    for c in cands:
        if c["A"] in counts:
            c["primes_n_below_100000"], c["C_from_count"] = counts[c["A"]]

    seconds = time.perf_counter() - t_all if t_all else s.sieve_s
    summary = {"label": s.label, "forced_primes_up_to": max(s.forced) if s.forced else None,
               "A0": s.A0, "L": s.L, "t_below": s.M, "pairings_total": s.pairings,
               "pairings_done": s.done_pairs, "complete": s.complete, "survivors": s.survivors,
               "sieve_seconds": s.sieve_s, "total_seconds": seconds,
               "rediscovered_rank": rediscovered, "candidates": cands}
    summary.update(extra or {})
    os.makedirs(OUT, exist_ok=True)
    with open(os.path.join(OUT, f"gpu_{s.label}.json"), "w") as f:
        json.dump(summary, f, indent=2)

    small = s.L == 1
    print(f"\n  {'A' if small else 'digits':>26}  C(1e6)   C(1e7)   C(1e8)   primes n<1e5  C from count  "
          f"{'note' if small else 'first primes not dodged'}")
    for c in cands[:20]:
        cnt = (f"{c['primes_n_below_100000']:>8,}      {c['C_from_count']:.3f}"
               if "C_from_count" in c else " " * 19)
        lead = f"{c['A']:>26,}" if small else f"{c['digits']:>26}"
        tail = (c["known"] or "") if small else str(c["first_primes_not_dodged"])
        print(f"  {lead}  {c['C_1e6']:.5f}  {c['C_1e7']:.5f}  {c['C_1e8']:.5f}  {cnt}   {tail}")
    if not small:
        print(f"\nbest: n^2 + n + {cands[0]['A']}")
    return summary


def run_level(level):
    t_all = time.perf_counter()
    s = level_search(level)
    print(f"level {level}: A below {s.M:.3e}; {s.n1:,} x {s.n2:,} = {s.pairings:.3e} pairings; "
          f"bit patterns for primes {s.qs[0]}..{s.qs[-1]}; setup {s.setup_s:.0f}s", flush=True)
    kept = s.run()
    print(f"sieve+score: {s.sieve_s:.0f}s, {s.survivors:,} survivors dodge every prime up to {s.qs[-1]}",
          flush=True)
    report(s, kept, t_all=t_all, extra={"A_below": s.M})
    seconds = time.perf_counter() - t_all
    print(f"total {seconds:.0f}s; {s.M / seconds:.2e} values of A covered per second")


def run_forced(p0, minutes, seed=0, n_outer=2):
    t_all = time.perf_counter()
    s = forced_search(p0, seed=seed, n_outer=n_outer)
    digits = len(str(s.A0 + s.L * s.M))
    print(f"forced: every prime <= {p0} dodged by construction (L has {len(str(s.L))} digits); "
          f"A up to {digits} digits\n  two-sided groups {s.g2} x {s.g1} x outer {s.g1_outer}; "
          f"bit patterns for {s.qs[0]}..{s.qs[-1]}\n  {s.pairings:.3e} pairings available; "
          f"budget {minutes} min; setup {s.setup_s:.0f}s", flush=True)
    kept = s.run(minutes=minutes)
    print(f"sieve+score: {s.sieve_s:.0f}s, {s.done_pairs:.3e} pairings done "
          f"({s.done_pairs / s.sieve_s:.2e}/s), {s.survivors:,} survivors dodge every prime up to "
          f"{s.qs[-1]}", flush=True)
    report(s, kept, t_all=t_all, extra={"max_digits": digits, "seed": seed})
    print(f"total {time.perf_counter() - t_all:.0f}s")


if __name__ == "__main__":
    args = sys.argv[1:]
    if args[:1] == ["selftest"]:
        sys.exit(0 if selftest() else 1)
    elif args[:1] == ["run"] and len(args) == 2:
        run_level(args[1])
    elif args[:1] == ["forced"] and len(args) >= 3:
        run_forced(int(args[1]), float(args[2]), *(int(x) for x in args[3:5]))
    else:
        print(__doc__)
