"""Best C for n^2 + n + A at each number of digits of A: ours (every version, rerun and run) and published.
Prints a plain table to copy. Writes results/quadratic_best_by_digits.md as well.

  python software/best_table.py
"""
import json
import os
import re

import _paths

RES = os.path.join(_paths.ROOT, "results")


def read(name):
    try:
        return json.load(open(os.path.join(RES, name), encoding="utf-8"))
    except (OSError, ValueError):
        return None


def first(r):
    b = r.get("best") if isinstance(r, dict) else None
    b = b[0] if isinstance(b, list) and b else b
    return b if isinstance(b, dict) and "C_1e8" in b else None


ours = {}  # digits -> (C, A, source)


def offer(D, C, A, src):
    if D not in ours or C > ours[D][0] + 1e-9:
        ours[D] = (C, str(A), src)


for name, ver in (("quadratic_digits.json", "v1"), ("quadratic_digits_v2.json", "v2"),
                  ("quadratic_digits_v3.json", "v3"), ("quadratic_digits_v4.json", "v4")):
    d = read(name) or {}
    stores = [("main run", d.get("sizes", {}))]
    stores += [(f"rerun {t}", s) for t, s in d.get("reruns", {}).items()]
    stores += [(f"run {t}", s) for t, s in d.get("runs", {}).items()]
    for label, s in stores:
        for k, r in s.items():
            b = first(r) if k.isdigit() else None
            if b:
                src = f"{ver} {label}" + (f", seed {b['seed']}" if "seed" in b else "")
                offer(int(k), b["C_1e8"], b["A"], src)

for name, lab in (("gpu_forced131_seed0.json", "round 3, 10 min"), ("gpu_forced401_seed0.json", "round 3, 10 min")):
    d = read(name) or {}
    for c in d.get("candidates", []):
        offer(len(str(c["A"])), c["C_1e8"], c["A"], lab)

pub = {}
for line in open(os.path.join(RES, "round58_published.md"), encoding="utf-8"):
    m = re.match(r"\|\s*(\d+)\s*\|\s*(\d\.\d+)\s*\|\s*(\d*)\s*\|", line)
    if m:
        D = int(m.group(1))
        if D not in pub or float(m.group(2)) > pub[D][0]:
            pub[D] = (float(m.group(2)), m.group(3))

rows = ["digits | best C (ours) | A | where found | published C"]
for D in sorted(set(ours) | set(pub)):
    C, A, src = ours.get(D, (None, "", ""))
    p = pub.get(D)
    ptxt = f"{p[0]:.7f}" if p else "-"
    if p and (C is None or p[0] > C + 1e-6):
        ptxt += " (higher than ours)"
    rows.append(f"{D} | {C:.7f} | {A} | {src} | {ptxt}" if C is not None else f"{D} | - | - | - | {ptxt}")
text = "\n".join(rows)
print(text)
with open(os.path.join(RES, "quadratic_best_by_digits.md"), "w", encoding="utf-8") as f:
    f.write("# Best C for n^2 + n + A by digits of A (C summed to 10^8; Euler's 41 = 3.3197732)\n\n" + text + "\n")
