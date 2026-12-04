"""Rounds 58 and 59: every method's best C for n^2 + n + A at each number of digits of A, in one picture.

Top: version 1 (round 58), version 2 (round 59, when run), targeted reruns, our earlier longer searches,
published values, and the band where a random search of the same size would be expected to end (10% to 90%).
Bottom: version 2 minus version 1 at each size (only sizes both have run).

  python software/fig_quadratic_methods.py      -> paper/figures/fig_quadratic_methods.png
"""
import json
import os
import re

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402

import _paths

ROOT = _paths.ROOT
RES = os.path.join(ROOT, "results")


def load(name):
    p = os.path.join(RES, name)
    return json.load(open(p, encoding="utf-8")) if os.path.exists(p) else {}


def best(rec):
    b = rec.get("best")
    if isinstance(b, list):
        b = b[0] if b else None
    return b["C_1e8"] if b else None


v1 = {int(k): best(r) for k, r in load("quadratic_digits.json").get("sizes", {}).items() if best(r)}
d2 = load("quadratic_digits_v2.json")
v2 = {int(k): best(r) for k, r in d2.get("sizes", {}).items() if best(r)}
reruns = {}
for tag, recs in d2.get("reruns", {}).items():
    for k, r in recs.items():
        if best(r):
            reruns[int(k)] = max(reruns.get(int(k), 0), best(r))
ceil = {int(k): v for k, v in load("quadratic_ceiling.json").get("sizes", {}).items()}
earlier = [(19, 5.44160), (69, 5.84198), (182, 6.29257)]      # our longer searches of rounds 2 and 3

pub = []                                                       # published positive-A values (results/round58_published.md)
for line in open(os.path.join(RES, "round58_published.md"), encoding="utf-8"):
    m = re.match(r"\|\s*(\d+)\s*\|\s*(\d\.\d+)\s*\|", line)
    if m:
        pub.append((int(m.group(1)), float(m.group(2))))

INK, MUTED, GRID = "#1e242b", "#59636e", "#e3e0d8"
C1, C2, CR, CE, CB = "#2a78d6", "#eb6834", "#1baf7a", "#6250d6", "#c9ced4"

has_diff = bool(set(v1) & set(v2))
fig, axes = plt.subplots(2 if has_diff else 1, 1, figsize=(10.5, 7.6 if has_diff else 5.6), dpi=150, sharex=True,
                         gridspec_kw={"height_ratios": [3, 1.2]} if has_diff else None)
ax = axes[0] if has_diff else axes

Ds = sorted(ceil)
ax.fill_between(Ds, [ceil[D]["p10"] for D in Ds], [ceil[D]["p90"] for D in Ds], color=CB, alpha=0.45, lw=0, zorder=0,
                label="where a search of every A of that size would be expected to end (10% to 90%)")
xs = sorted(v1)
ax.plot(xs, [v1[D] for D in xs], color=C1, lw=1.2, marker="o", ms=2.6, zorder=2, label="version 1 (round 58, 2 minutes a size)")
if v2:
    xs = sorted(v2)
    ax.plot(xs, [v2[D] for D in xs], color=C2, lw=1.2, marker="o", ms=2.6, zorder=3,
            label="version 2, focused (round 59, 2 minutes a size)")
if reruns:
    ax.scatter(list(reruns), list(reruns.values()), marker="*", s=90, color=CR, edgecolors="white", lw=0.5, zorder=5,
               label="version 2, targeted reruns")
ax.scatter([x for x, y in earlier], [y for x, y in earlier], s=60, facecolors="none", edgecolors=CE, lw=1.6, zorder=4,
           label="our earlier longer searches (rounds 2 and 3)")
ax.scatter([x for x, y in pub], [y for x, y in pub], marker="^", s=34, color=INK, zorder=4,
           label="published (OEIS, Fung & Williams 1990, Jacobson & Williams 2003)")
ax.set_ylabel("C (Euler's 41 = 3.32)", color=INK)
ax.set_title("The richest n² + n + A found for each size of A, by method", color=INK, fontsize=13, loc="left")
ax.legend(loc="lower right", fontsize=8, frameon=False)

if has_diff:
    bx = axes[1]
    both = sorted(set(v1) & set(v2))
    diff = [v2[D] - v1[D] for D in both]
    bx.bar(both, diff, width=0.8, color=[C2 if x > 0 else C1 for x in diff], zorder=2)
    bx.axhline(0, color=MUTED, lw=0.8)
    bx.set_ylabel("version 2 − version 1", color=INK, fontsize=9)
    up, down = sum(x > 1e-9 for x in diff), sum(x < -1e-9 for x in diff)
    bx.text(0.01, 0.92, f"version 2 higher at {up} sizes, lower at {down}, equal at {len(diff) - up - down}",
            transform=bx.transAxes, fontsize=8.5, color=MUTED, va="top")

for a in (axes if has_diff else [axes]):
    a.grid(True, color=GRID, lw=0.7)
    a.set_axisbelow(True)
    for s in ("top", "right"):
        a.spines[s].set_visible(False)
    for s in ("left", "bottom"):
        a.spines[s].set_color(MUTED)
    a.tick_params(colors=MUTED)
(axes[-1] if has_diff else axes).set_xlabel("number of digits of A", color=INK)
(axes[-1] if has_diff else axes).set_xlim(0, max(list(v1) + list(v2) + [150]) + 3)
fig.text(0.01, 0.005, "C is the product over primes below 10^8. Only 2 to 12 digits are complete searches; above that it is "
         "the best found in the time given.\nThe band is a model (random independent residues) that matches the complete "
         "searches at 5 to 12 digits. Published values above 19 digits were computed assuming ERH.",
         fontsize=7.5, color=MUTED)
fig.tight_layout(rect=(0, 0.04, 1, 1))
out = os.path.join(ROOT, "paper", "figures", "fig_quadratic_methods.png")
fig.savefig(out)
print("wrote", out)
