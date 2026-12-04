"""Round 59: where does the card time go? Times the sieve kernel, the scoring kernel and the rest, for version 1
and version 2, at a few sizes (20 seconds each). Diagnostic only.

  python software/profile_v2.py 50 150
"""
import sys
import time

import _paths  # noqa: F401
import cupy as cp
import gpu_quadratics as gq
import gpu_quadratics_focus as gf
import quadratic_digits_v2 as v2

T = {}


def timed(name, fn):
    def call(*a):
        cp.cuda.Device().synchronize()
        t0 = time.perf_counter()
        r = fn(*a)
        cp.cuda.Device().synchronize()
        T[name] = T.get(name, 0.0) + time.perf_counter() - t0
        return r
    return call


gq.K_SIEVE = timed("sieve_old", gq.K_SIEVE)
gq.K_SCORE = timed("score", gq.K_SCORE)
gf.K_SIEVE_FOCUS = timed("sieve_new", gf.K_SIEVE_FOCUS)
gf.K_SIEVE_FOCUS2 = timed("sieve_new2", gf.K_SIEVE_FOCUS2)
gf.K_WORD_RANGES = timed("word_ranges", gf.K_WORD_RANGES)
gq.Search.thresholds = (lambda f: (lambda self, u: timed("thresholds", lambda x: f(self, x))(u)))(gq.Search.thresholds)

for D in [int(x) for x in sys.argv[1:]]:
    for focus in (False, True):
        T.clear()
        s = v2.build_forced(D, 0.34, seed=0, focus=focus)
        t0 = time.perf_counter()
        s.run(keep_top=300, progress=False, cap=1 << 25, minutes=0.34)
        wall = time.perf_counter() - t0
        share = s.window_share if focus else v2._share(s, D)
        rest = wall - sum(T.values())
        print(f"{D} digits {'new' if focus else 'old'}: wall {wall:.1f}s, pairings {s.done_pairs:.3g}, in-window/s "
              f"{s.done_pairs * share / wall:.3g}; " + ", ".join(f"{k} {v:.1f}s" for k, v in T.items())
              + f", other {rest:.1f}s", flush=True)
