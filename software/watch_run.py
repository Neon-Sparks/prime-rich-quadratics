"""Watches one run stored under runs/TAG in any results/quadratic_digits*.json (a run may be split between versions,
as round 63's: sweeps in version 4, the rest in version 1; its sizes are put together) and prints one line per
batch of finished sizes, each compared with our own best at that size before this run (every version and
run, our earlier searches; published values shown separately). Exits when sizes D1..D2 are all done.

  python software/watch_run.py TAG D1 D2 [BATCH] [SKIP_TO]
"""
import json
import os
import re
import sys
import time

import _paths

RES = os.path.join(_paths.ROOT, "results")
TAG, D1, D2 = sys.argv[1], int(sys.argv[2]), int(sys.argv[3])
BATCH = int(sys.argv[4]) if len(sys.argv) > 4 else 10
SKIP_TO = int(sys.argv[5]) if len(sys.argv) > 5 else D1 - 1


def best(r):
    b = r.get("best") if isinstance(r, dict) else None
    b = b[0] if isinstance(b, list) and b else b
    return b["C_1e8"] if isinstance(b, dict) else None


def read(name):
    try:
        return json.load(open(os.path.join(RES, name), encoding="utf-8"))
    except (OSError, ValueError):
        return None


PUB = {}
for _line in open(os.path.join(RES, "round58_published.md"), encoding="utf-8"):
    _m = re.match(r"\|\s*(\d+)\s*\|\s*(\d\.\d+)\s*\|", _line)
    if _m:
        PUB[int(_m.group(1))] = max(PUB.get(int(_m.group(1)), 0), float(_m.group(2)))


def known():
    k = {}                                 # our own results only (user: "Change it to our best"); published shown apart
    stores = []
    for name in ("quadratic_digits.json", "quadratic_digits_v2.json", "quadratic_digits_v3.json", "quadratic_digits_v4.json"):
        d = read(name) or {}
        stores.append(d.get("sizes", {}))
        stores += [s for t, s in d.get("reruns", {}).items()]
        stores += [s for t, s in d.get("runs", {}).items() if t != TAG]
    for name in ("gpu_forced131_seed0.json", "gpu_forced401_seed0.json"):   # round 3's ten-minute searches
        for c in (read(name) or {}).get("candidates", []):
            D = len(str(c["A"]))
            k[D] = max(k.get(D, 0), c["C_1e8"])
    for s in stores:
        for key, r in s.items():
            if key.isdigit() and best(r):
                k[int(key)] = max(k.get(int(key), 0), best(r))
    return k


K = known()
shown = set(range(SKIP_TO + 1))
while True:
    s = None
    for name in ("quadratic_digits.json", "quadratic_digits_v2.json", "quadratic_digits_v3.json", "quadratic_digits_v4.json"):
        d = read(name)
        if d and TAG in d.get("runs", {}):
            s = dict(s or {}, **d["runs"][TAG])
    if s is None:
        time.sleep(5)
        continue
    done = sorted(int(k) for k, r in s.items() if k.isdigit() and best(r) and D1 <= int(k) <= D2)
    new = [D for D in done if D not in shown]
    total = D2 - D1 + 1
    if len(new) >= BATCH or (new and len(done) >= total):
        parts, up, down = [], 0, 0
        for D in new:
            c, k = best(s[str(D)]), K.get(D)
            if k is None:
                parts.append(f"{D}: {c:.4f}")
                continue
            up += c > k + 1e-6
            down += c < k - 1e-6
            b0 = s[str(D)]["best"][0]
            tag = "NEW BEST " if c > k + 1e-6 else ""
            pub = f", published {PUB[D]:.4f} ({c - PUB[D]:+.4f})" if D in PUB else ""
            sd = f", seed {b0['seed']}" if b0.get("seed") is not None else ""
            parts.append(f"{D}: {tag}{c:.4f} (our best {k:.4f}, {c - k:+.4f}{pub}{sd})")
        print(f"sizes {new[0]}-{new[-1]} done ({len(done)} of {total}): above our best at {up}, below at {down}; "
              + "; ".join(parts), flush=True)
        shown.update(new)
    if len(done) >= total:
        print("ALL SIZES DONE", flush=True)
        break
    time.sleep(30)
