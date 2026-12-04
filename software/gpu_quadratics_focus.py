"""Round 59: the round 58 search with a size window ("focusing"). The old program is not changed.

The pairing step makes t = (M2*u1 + M1*u2) mod M for every good u1 (group 1) and good u2 (group 2), and
A = A0 + L*t. For one u1, as u2 runs up its sorted list, M2*u1 + M1*u2 rises and passes M once, so t is
increasing on two stretches. The A with the wanted number of digits are a window tlo <= t < thi, which
therefore meets the sorted u2 list in at most two runs of consecutive entries. FocusSearch finds those runs
for every u1 (exact integer arithmetic) and the card only looks at the 64-entry words that touch them.
Words wholly outside the window are skipped; words on its edge are done whole, and the edge pieces are
dropped later by the same digits filter as before. So the survivors with the wanted number of digits are
exactly those of the old search, found with less work (test 69A).

  python software/gpu_quadratics_focus.py selftest     focused = unfocused within the window, on small searches
"""
import math
import sys
import time

import numpy as np

import _paths  # noqa: F401
import gpu_quadratics as gq
from gpu_quadratics import cp, Search, grid

KERNEL = r'''
// The old sieve kernel with one change: a thread whose 64-entry word of group 2 lies wholly outside the
// row's window runs (wr[4i..4i+3] = word ranges [w0a, w1a) and [w0b, w1b)) returns at once.
extern "C" __global__ void sieve_focus(const unsigned long long* masks, const int* rowoff, const int* qs,
        const int* Mq, const unsigned short* a1, const int* thr, const int* wr, int K, int W,
        long long total, unsigned int* counter, unsigned int cap, int* out_i, int* out_j) {
    long long idx = (long long)blockIdx.x * blockDim.x + threadIdx.x;
    if (idx >= total) return;
    int i = (int)(idx / W), w = (int)(idx % W);
    const int* R = wr + 4LL * i;
    if (!((w >= R[0] && w < R[1]) || (w >= R[2] && w < R[3]))) return;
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
'''
KERNEL += r'''
// Version 2.1 of the sieve: one block row per value of group 1 (blockIdx.x = i), threads only over the words
// inside the window (no 64-bit division, no thread for a skipped word). The second range starts after the
// first, so the word where they meet is done once.
extern "C" __global__ void sieve_focus2(const unsigned long long* masks, const int* rowoff, const int* qs,
        const int* Mq, const unsigned short* a1, const int* thr, const int* wr, int K, int W,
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
            unsigned long long xx = masks[(long long)(rowoff[k] + a[k]) * W + w];
            unsigned long long y = masks[(long long)(rowoff[k] + r) * W + w];
            v &= (xx & low) | (y & ~low);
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

// The window's word ranges for each row, in one launch (the same arithmetic as FocusSearch.word_ranges_py).
// q = floor(M2*u1/M1), r = M2*u1 - q*M1 exactly; for each bound T = Tq*M1 + Tr the least u2 with
// M2*u1 + M1*u2 >= T is b = Tq - q + (r < Tr), clipped to [0, M2]; j = first index with u2[j] >= b.
__device__ long long lower_bound(const long long* u2, long long n2, long long b) {
    long long lo = 0, hi = n2;
    while (lo < hi) { long long mid = (lo + hi) >> 1; if (u2[mid] < b) lo = mid + 1; else hi = mid; }
    return lo;
}
extern "C" __global__ void word_ranges(const long long* u1, int n, unsigned long long M1, unsigned long long M2,
        double ratio, const long long* Tq, const long long* Tr, const long long* u2, long long n2, int* wr) {
    int i = blockIdx.x * blockDim.x + threadIdx.x;
    if (i >= n) return;
    unsigned long long x = (unsigned long long)u1[i];
    long long q = (long long)floor((double)x * ratio);
    long long r = (long long)(x * M2 - (unsigned long long)q * M1);
    for (int k = 0; k < 3; k++) {
        if (r < 0) { q -= 1; r += (long long)M1; }
        if (r >= (long long)M1) { q += 1; r -= (long long)M1; }
    }
    long long j[4];
    for (int k = 0; k < 4; k++) {
        long long b = Tq[k] - q + (r < Tr[k] ? 1 : 0);
        if (b < 0) b = 0;
        if (b > (long long)M2) b = (long long)M2;
        j[k] = lower_bound(u2, n2, b);
    }
    for (int s = 0; s < 2; s++) {
        long long j0 = j[2 * s], j1 = j[2 * s + 1];
        int w0 = 0, w1 = 0;
        if (j1 > j0) { w0 = (int)(j0 >> 6); w1 = (int)((j1 + 63) >> 6); }
        wr[4 * i + 2 * s] = w0;
        wr[4 * i + 2 * s + 1] = w1;
    }
}
'''
_mod = cp.RawModule(code=KERNEL)
_k = {}


def K_SIEVE_FOCUS(*args):
    if "f" not in _k:
        _k["f"] = _mod.get_function("sieve_focus")
    return _k["f"](*args)


def K_SIEVE_FOCUS2(*args):
    if "f2" not in _k:
        _k["f2"] = _mod.get_function("sieve_focus2")
    return _k["f2"](*args)


def K_WORD_RANGES(*args):
    if "w" not in _k:
        _k["w"] = _mod.get_function("word_ranges")
    return _k["w"](*args)


def ceil_div(a, b):
    return -((-a) // b)


class FocusSearch(Search):
    """A Search that only visits t with lo <= A0 + L*t < hi (window = (lo, hi)); window None = old search."""

    kernel = "focus2"            # "focus": the first version (every word gets a thread that may return at once)

    def __init__(self, *args, window=None, **kw):
        super().__init__(*args, **kw)
        self.window = window
        if window is not None:
            lo, hi = window
            tlo = min(max(ceil_div(lo - self.A0, self.L), 0), self.M)
            thi = min(max(ceil_div(hi - self.A0, self.L), 0), self.M)
            self.tlo, self.thi = tlo, thi
            # bounds T for u2: no wrap  M2*u1 + M1*u2 in [tlo, thi);  wrap  in [tlo + M, thi + M)
            self.Tqr = [divmod(T, self.M1) for T in (tlo, thi, tlo + self.M, thi + self.M)]
            self.window_share = (thi - tlo) / self.M

    def q_r(self, u1b):
        """q = floor(M2*u1 / M1) and r = M2*u1 - q*M1 (0 <= r < M1), exact, for a cupy int64 array."""
        q = cp.floor(u1b.astype(cp.float64) * (float(self.M2) / float(self.M1))).astype(cp.int64)
        r = (u1b.astype(cp.uint64) * cp.uint64(self.M2) - q.astype(cp.uint64) * cp.uint64(self.M1)).view(cp.int64)
        for _ in range(3):                                   # the float estimate is off by at most one or two
            neg = r < 0
            q, r = q - neg.astype(cp.int64), r + neg.astype(cp.int64) * self.M1
            big = r >= self.M1
            q, r = q + big.astype(cp.int64), r - big.astype(cp.int64) * self.M1
        return q, r

    def word_ranges(self, u1b):
        """int32 array (n, 4): the word ranges [w0a, w1a), [w0b, w1b) of u2 indices inside the window.
        One kernel launch; word_ranges_py is the same in cupy array operations (used by the self-test)."""
        if not hasattr(self, "d_Tq"):
            self.d_Tq = cp.asarray(np.array([q for q, r in self.Tqr], np.int64))
            self.d_Tr = cp.asarray(np.array([r for q, r in self.Tqr], np.int64))
        n = len(u1b)
        wr = cp.empty((n, 4), cp.int32)
        K_WORD_RANGES(*grid(n), (u1b.astype(cp.int64), np.int32(n), np.uint64(self.M1), np.uint64(self.M2),
                                 np.float64(float(self.M2) / float(self.M1)), self.d_Tq, self.d_Tr, self.d_u2,
                                 np.int64(self.n2), wr))
        return wr

    def word_ranges_py(self, u1b):
        """The same as word_ranges, written with cupy array operations."""
        q, r = self.q_r(u1b)
        js = []
        for Tq, Tr in self.Tqr:
            b = Tq - q + (r < Tr).astype(cp.int64)          # least u2 with M2*u1 + M1*u2 >= T
            b = cp.clip(b, 0, self.M2)
            js.append(cp.searchsorted(self.d_u2, b, side="left").astype(cp.int64))
        out = []
        for j0, j1 in ((js[0], js[1]), (js[2], js[3])):
            empty = j1 <= j0
            w0 = cp.where(empty, 0, j0 >> 6)
            w1 = cp.where(empty, 0, (j1 + 63) >> 6)
            out += [w0, w1]
        return cp.stack(out, axis=1).astype(cp.int32)

    def run(self, keep_top=300, keep_all=False, progress=True, cap=1 << 23, minutes=None):
        if self.window is None:
            return super().run(keep_top=keep_top, keep_all=keep_all, progress=progress, cap=cap, minutes=minutes)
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
                if self.kernel == "focus2":
                    len0 = wr[:, 1] - wr[:, 0]
                    b0 = cp.where(len0 == 0, wr[:, 2], cp.maximum(wr[:, 2], wr[:, 1]))
                    lens = len0 + cp.maximum(wr[:, 3] - b0, 0)
                    maxlen = W + 1                          # an upper bound: no wait for the card here
                    words_visited = words_visited + lens.sum(dtype=cp.int64)
                    if n:
                        block = min(256, max(32, (maxlen + 31) // 32 * 32))
                        K_SIEVE_FOCUS2((n, (maxlen + block - 1) // block), (block,),
                                       (self.masks, self.d_rowoff, self.d_qs, self.d_Mq, a1, thrb, wr.ravel(),
                                        np.int32(K), np.int32(W), counter, np.uint32(cap), out_i, out_j))
                else:
                    words_visited += int((wr[:, 1] - wr[:, 0]).sum() + (wr[:, 3] - wr[:, 2]).sum())
                    total = n * W
                    K_SIEVE_FOCUS(*grid(total), (self.masks, self.d_rowoff, self.d_qs, self.d_Mq, a1, thrb,
                                                 wr.ravel(), np.int32(K), np.int32(W), np.int64(total), counter,
                                                 np.uint32(cap), out_i, out_j))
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
def in_window_values(s, kept, lo, hi):
    u1, u2, wr, sc = kept
    return sorted(v for v in (s.value(a, b, w) for a, b, w in zip(u1, u2, wr)) if lo <= v < hi)


def selftest():
    """Small searches run to the end both ways: the A inside a window must be identical, and every A the
    brute force finds inside the window must be there. Windows include edges, empty and whole ranges."""
    ok = True
    cases = [
        ("forced tiny", dict(g1=[17], g2=[11, 13], masks=[23, 29, 31], forced=[2, 3, 5, 7], g1_outer=[19], seed=1)),
        ("forced small", dict(g1=[17, 19], g2=[11, 13], masks=[31, 37], forced=[2, 3, 5, 7], g1_outer=[23, 29], seed=2)),
        ("sweep small", dict(g1=[17, 19, 23], g2=[2, 3, 5, 7, 11, 13], masks=[29, 31, 37, 41])),
    ]
    rng = np.random.default_rng(7)
    for name, kw in cases:
        g1, g2, masks = kw.pop("g1"), kw.pop("g2"), kw.pop("masks")
        old = Search(g1, g2, masks, **kw)
        ko = old.run(keep_all=True, progress=False)
        allv = sorted(old.value(a, b, w) for a, b, w in zip(*ko[:3]))
        ref = gq.brute(old)
        ok &= allv == ref
        top = old.A0 + old.L * old.M
        wins = [(old.A0, top), (old.A0 + old.L * (old.M // 3), old.A0 + old.L * (2 * old.M // 3)),
                (old.A0 + old.L * 5, old.A0 + old.L * 6), (0, 10 ** 30)]
        for _ in range(6):
            a, b = sorted(int(x) for x in rng.integers(old.A0, top, 2))
            wins.append((a, b))
        for lo, hi in wins:
            f = FocusSearch(g1, g2, masks, window=(lo, hi), **kw)
            for c in f.outer[:3]:                       # the one-launch kernel against the cupy version
                u1b = (f.d_base + int(c)) % f.M1
                ok &= bool((f.word_ranges(u1b) == f.word_ranges_py(u1b)).all())
            kf = f.run(keep_all=True, progress=False)
            got = in_window_values(f, kf, lo, hi)
            want = [v for v in allv if lo <= v < hi]
            same = got == want
            ok &= same
            saved = 1 - f.words_visited / max(1, f.n1 * f.W)
            print(f"[{name}] window share {getattr(f, 'window_share', 1):.3f}: focused {len(got):,} in window, "
                  f"old {len(want):,} -> {'identical' if same else 'MISMATCH'}  (words skipped {saved:.0%})")
    print("SELFTEST", "PASS" if ok else "FAIL")
    return ok


if __name__ == "__main__":
    if sys.argv[1:2] == ["selftest"]:
        sys.exit(0 if selftest() else 1)
    print(__doc__)
