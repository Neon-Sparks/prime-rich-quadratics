"""Round 61: the search engine of version 4, "penalty budget". Versions 1 to 3 are not changed; this file builds on
version 2's focused search like version 3 does.

Version 3 lets a candidate miss at most one of the LAST FOUR filter primes, whatever they cost. Version 4 gives
every candidate a penalty budget B instead (suggested by an outside review, ChatGPT, 4 Dec 2026). Missing a
prime p costs at most c(p) = log(p / (p - 2)), about 2/(p - 1), of log C (dodged: factor 1 + 1/(p-1); missed:
1 - 1/(p-1)). Each filter prime gets a weight from its cost:
    weight 1   if c(p) <= B/2      (two such misses fit in the budget)
    weight 2   if c(p) <= B        (one such miss fits)
    hard       otherwise           (a miss throws the candidate out, as in version 2)
and a candidate survives if its misses weigh 2 or less. Rounding each cost up to a half budget never lets through
a combination that costs more than B, though it turns away a few that cost a little less.

The sieve keeps three bit-sliced words: s0 = nothing spent, s1 = at most 1 spent, s2 = at most 2 spent.
For a dodge word x:  weight 1:  s2 = (s2 & x) | (s1 & ~x);  s1 = (s1 & x) | (s0 & ~x);  s0 &= x
                     weight 2:  s2 = (s2 & x) | (s0 & ~x);  s1 &= x;  s0 &= x
                     hard:      s0 &= x;  s1 &= x;  s2 &= x
The primes that may be missed are scored exactly, as in version 3.

  python software/gpu_quadratics_budget.py selftest     budget search = brute force on small searches; scores checked
"""
import math
import sys
import time

import numpy as np

import _paths  # noqa: F401
import gpu_quadratics as gq
import gpu_quadratics_focus as gf
from gpu_quadratics import cp, grid
from gpu_quadratics_focus import FocusSearch

KERNEL = r'''
extern "C" __global__ void sieve_budget(const unsigned long long* masks, const int* rowoff, const int* qs,
        const int* Mq, const unsigned short* a1, const int* thr, const int* wr, int K, int W, const int* wk,
        unsigned int* counter, unsigned int cap, int* out_i, int* out_j) {
    int i = blockIdx.x;
    int x = blockIdx.y * blockDim.x + threadIdx.x;
    const int* R = wr + 4LL * i;
    int len0 = R[1] - R[0];
    int b0 = R[2] > R[1] ? R[2] : R[1];
    if (len0 == 0) b0 = R[2];
    int len1 = R[3] - b0;
    if (len1 < 0) len1 = 0;
    if (x >= len0 + len1) return;
    int w = x < len0 ? R[0] + x : b0 + (x - len0);
    if (w >= W) return;
    int t = thr[i], tw = t >> 6;
    const unsigned short* a = a1 + (long long)i * K;
    unsigned long long low = (w == tw) ? ((1ULL << (t & 63)) - 1ULL) : 0ULL;
    unsigned long long s0 = ~0ULL, s1 = ~0ULL, s2 = ~0ULL;
    for (int k = 0; k < K; k++) {
        unsigned long long xx;
        if (w < tw) {
            xx = masks[(long long)(rowoff[k] + a[k]) * W + w];
        } else {
            int r = (int)a[k] - Mq[k];
            if (r < 0) r += qs[k];
            unsigned long long y = masks[(long long)(rowoff[k] + r) * W + w];
            if (w > tw) xx = y;
            else xx = (masks[(long long)(rowoff[k] + a[k]) * W + w] & low) | (y & ~low);
        }
        int wt = wk[k];
        if (wt == 1) {
            s2 = (s2 & xx) | (s1 & ~xx);
            s1 = (s1 & xx) | (s0 & ~xx);
            s0 &= xx;
        } else if (wt == 2) {
            s2 = (s2 & xx) | (s0 & ~xx);
            s1 &= xx;
            s0 &= xx;
        } else {
            s0 &= xx; s1 &= xx; s2 &= xx;
        }
        if (!s2) return;
    }
    unsigned long long v = s2;
    unsigned int n = (unsigned int)__popcll(v);
    unsigned int pos = atomicAdd(counter, n);
    while (v) {
        int bit = __ffsll((long long)v) - 1;
        v &= v - 1;
        if (pos < cap) { out_i[pos] = i; out_j[pos] = w * 64 + bit; }
        pos++;
    }
}
'''
_mod = cp.RawModule(code=KERNEL)
_k = {}


def K_SIEVE_BUDGET(*args):
    if "b" not in _k:
        _k["b"] = _mod.get_function("sieve_budget")
    return _k["b"](*args)


def miss_cost(p):
    """The most a miss at p can take off log C: dodged 1 + 1/(p-1) against missed 1 - 1/(p-1)."""
    return math.log(p / (p - 2))


def weight(p, budget):
    if budget is None or budget <= 0:
        return 0
    c = miss_cost(p)
    return 1 if c <= budget / 2 else 2 if c <= budget else 0


class BudgetSearch(FocusSearch):
    """Version 2's focused search where each candidate may miss filter primes up to a penalty budget (a fraction
    of log C, e.g. 0.01). budget None or 0: no misses (keeps exactly what version 2 keeps)."""

    def __init__(self, g1, g2, masks, *args, budget=None, **kw):
        masks = list(masks)
        self.budget = budget
        self.weights = [weight(q, budget) for q in masks]
        self.soft = [q for q, w in zip(masks, self.weights) if w]
        super().__init__(g1, g2, masks, *args, **kw)
        self.d_wk = cp.asarray(np.array(self.weights, np.int32))
        self.base -= sum(math.log(p / (p - 1)) for p in self.soft)     # scored instead of assumed dodged

    def scoring_primes(self, top):
        return list(self.soft) + super().scoring_primes(top)

    def run(self, keep_top=300, keep_all=False, progress=True, cap=1 << 23, minutes=None):
        """Version 2.1's run (gpu_quadratics_focus.py) with the budget sieve."""
        assert self.window is not None, "version 4 always searches a window"
        K, W = len(self.qs), self.W
        batch = max(1, min(self.n_in, (1 << 30) // W, 1 << 20, getattr(self, "batch_limit", 1 << 30)))
        counter = cp.zeros(1, cp.uint32)
        out_i, out_j = cp.empty(cap, cp.int32), cp.empty(cap, cp.int32)
        scores = cp.empty(cap, cp.float32)
        keep, kept = [], 0
        survivors = done_pairs = words_visited = 0
        t0 = last = time.perf_counter()
        self.complete = True
        for oi, c in enumerate(self.outer):
            if minutes is not None and time.perf_counter() - t0 > minutes * 60:
                self.complete = False
                break
            for start in range(0, self.n_in, batch):
                u1b = (self.d_base[start:start + batch] + int(c)) % self.M1
                thrb = self.thresholds(u1b)
                wr = self.word_ranges(u1b)
                n = len(u1b)
                a1 = ((u1b[:, None] % self.d_q64[None, :]) * self.m2q[None, :]
                      % self.d_q64[None, :]).astype(cp.uint16)
                counter[0] = 0
                len0 = wr[:, 1] - wr[:, 0]
                b0 = cp.where(len0 == 0, wr[:, 2], cp.maximum(wr[:, 2], wr[:, 1]))
                lens = len0 + cp.maximum(wr[:, 3] - b0, 0)
                words_visited = words_visited + lens.sum(dtype=cp.int64)
                maxlen = W + 1
                if n:
                    block = min(256, max(32, (maxlen + 31) // 32 * 32))
                    K_SIEVE_BUDGET((n, (maxlen + block - 1) // block), (block,),
                                   (self.masks, self.d_rowoff, self.d_qs, self.d_Mq, a1, thrb, wr.ravel(),
                                    np.int32(K), np.int32(W), self.d_wk, counter, np.uint32(cap), out_i, out_j))
                ns = int(counter[0])
                if ns > cap:
                    raise RuntimeError(f"survivor buffer too small: {ns} > {cap}")
                survivors += ns
                done_pairs += n * self.n2
                if ns:
                    gq.K_SCORE(*grid(ns), (out_i, out_j, u1b, self.d_u2, thrb, self.d_sp, self.d_c32,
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
                    if not keep_all and kept > 3_000_000:
                        cols = [np.concatenate(col) for col in zip(*keep)]
                        best = np.argsort(cols[3])[::-1][:300_000]
                        keep, kept = [tuple(col[best] for col in cols)], 300_000
                now = time.perf_counter()
                if progress and now - last > 20:
                    last = now
                    print(f"  {done_pairs / self.pairings:7.2%} of pairings  {survivors:,} survivors  {now - t0:.0f}s",
                          flush=True)
        self.sieve_s = time.perf_counter() - t0
        self.survivors, self.done_pairs = survivors, done_pairs
        self.words_visited = int(words_visited)
        if not keep:
            z = np.zeros(0, np.int64)
            return z, z, np.zeros(0, np.uint8), np.zeros(0, np.float32)
        return tuple(np.concatenate(col) for col in zip(*keep))


# ------------------------------------------------------------------ self-test ----------
def brute_budget(s, lo, hi):
    """Every A = A0 + L*t in [lo, hi) dodging every group prime and every hard filter prime, whose misses among
    the weighted filter primes weigh 2 or less (plain numpy)."""
    t = np.arange(s.M, dtype=np.int64)
    for p in sorted(s.g1 + s.g1_outer + s.g2 + [q for q, w in zip(s.qs, s.weights) if not w]):
        t = t[s.ok(p)[t % p]]
    spent = np.zeros(len(t), np.int64)
    for q, w in zip(s.qs, s.weights):
        if w:
            spent += w * (~s.ok(q)[t % q]).astype(np.int64)
    t = t[spent <= 2]
    return sorted(v for v in (s.A0 + s.L * int(x) for x in t) if lo <= v < hi)


def score_py(s, a):
    from quadratics import log_factor_table
    return s.base + sum(float(log_factor_table(p)[a % p]) for p in s.sp)


def selftest():
    """Small searches with budgets that give weight-1, weight-2 and hard primes together: the kept set must equal
    the brute-force set in each window, scores must match a from-scratch sum, version 2's set must be inside it,
    and budget 0 must keep exactly version 2's set."""
    ok = True
    # costs: 23: 0.0910, 29: 0.0715, 31: 0.0667, 37: 0.0556, 41: 0.0500, 43: 0.0477, 47: 0.0435, 53: 0.0385,
    # 59: 0.0345, 61: 0.0333
    cases = [
        ("forced tiny", dict(g1=[17], g2=[11, 13], masks=[23, 29, 31], forced=[2, 3, 5, 7], g1_outer=[19], seed=1), 0.14),
        ("forced small", dict(g1=[17, 19], g2=[11, 13], masks=[31, 37, 41], forced=[2, 3, 5, 7], g1_outer=[23, 29],
                              seed=2), 0.06),
        ("sweep small", dict(g1=[17, 19, 23], g2=[2, 3, 5, 7, 11, 13], masks=[29, 31, 37, 41, 43, 47, 53, 59, 61]), 0.07),
    ]
    rng = np.random.default_rng(13)
    for name, kw, budget in cases:
        g1, g2, masks = kw.pop("g1"), kw.pop("g2"), kw.pop("masks")
        probe = BudgetSearch(g1, g2, masks, window=(0, 1), budget=budget, **kw)
        top = probe.A0 + probe.L * probe.M
        wins = [(probe.A0, top), (probe.A0 + probe.L * (probe.M // 3), probe.A0 + probe.L * (2 * probe.M // 3))]
        for _ in range(3):
            a, b = sorted(int(x) for x in rng.integers(probe.A0, top, 2))
            wins.append((a, b))
        for lo, hi in wins:
            s = BudgetSearch(g1, g2, masks, window=(lo, hi), budget=budget, **kw)
            u1, u2, wr, sc = s.run(keep_all=True, progress=False)
            vals = [s.value(a, b, w) for a, b, w in zip(u1, u2, wr)]
            got = sorted(v for v in vals if lo <= v < hi)
            want = brute_budget(s, lo, hi)
            same = got == want
            pick = rng.choice(len(vals), size=min(20, len(vals)), replace=False) if vals else []
            err = max([abs(float(sc[k]) - score_py(s, vals[k])) for k in pick] or [0.0])
            v2 = gf.FocusSearch(g1, g2, masks, window=(lo, hi), **kw)
            k2 = v2.run(keep_all=True, progress=False)
            v2vals = sorted(v for v in (v2.value(a, b, w) for a, b, w in zip(*k2[:3])) if lo <= v < hi)
            s0 = BudgetSearch(g1, g2, masks, window=(lo, hi), budget=0, **kw)
            k0 = s0.run(keep_all=True, progress=False)
            same_as_v2 = sorted(v for v in (s0.value(a, b, w) for a, b, w in zip(*k0[:3])) if lo <= v < hi) == v2vals
            good = same and err < 1e-3 and set(v2vals) <= set(got) and same_as_v2
            ok &= good
            print(f"[{name}] budget {budget}, weights {dict(zip(masks, s.weights))}: {len(got):,} kept (version 2 "
                  f"keeps {len(v2vals):,}), brute force {len(want):,} -> {'identical' if same else 'MISMATCH'}; "
                  f"score error {err:.1e}; budget 0 = version 2: {same_as_v2}")
    print("SELFTEST", "PASS" if ok else "FAIL")
    return ok


if __name__ == "__main__":
    if sys.argv[1:2] == ["selftest"]:
        sys.exit(0 if selftest() else 1)
    print(__doc__)
