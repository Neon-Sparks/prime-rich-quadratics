"""One run's results against everything else we know, drawn at the end of each run.

Top: this run's best C at each size; the best of every other run, version and our earlier searches; published
values; the band where a complete search would be expected to end. Bottom: this run minus the best of the others.

  python software/fig_quadratic_run.py TAG "TITLE"      -> paper/figures/run_TAG.png
TAG is a run name as stored under "runs" in any results/quadratic_digits*.json (e.g. seed152877702).
"""
import json
import os
import sys

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402

import _paths
import quadratic_record as qr

ROOT = _paths.ROOT
TAG = sys.argv[1]
TITLE = sys.argv[2] if len(sys.argv) > 2 else f"Run {TAG}"

this, other = {}, {}
for D, e in qr.winners():
    mine = e["found_by"].endswith(f"run {TAG}")
    tgt = this if mine else other
    tgt[D] = max(tgt.get(D, 0), e["C_1e8"])
pub = {D: p["C"] for D, p in qr.published().items()}
cp = os.path.join(ROOT, "results", "quadratic_ceiling.json")
ceil = {int(k): v for k, v in json.load(open(cp, encoding="utf-8")).get("sizes", {}).items()} if os.path.exists(cp) else {}

INK, MUTED, GRID = "#1e242b", "#59636e", "#e3e0d8"
CT, CO, CB, UP, DOWN = "#c4572b", "#2a78d6", "#c9ced4", "#1b8a5a", "#9aa3ad"

lo, hi = min(this), max(this)
fig, (ax, bx) = plt.subplots(2, 1, figsize=(10.5, 7.6), dpi=150, sharex=True, gridspec_kw={"height_ratios": [3, 1.3]})
Ds = [D for D in sorted(ceil) if lo - 1 <= D <= hi + 1]
if Ds:
    ax.fill_between(Ds, [ceil[D]["p10"] for D in Ds], [ceil[D]["p90"] for D in Ds], color=CB, alpha=0.45, lw=0,
                    zorder=0, label="where a complete search would be expected to end (model, 10% to 90%)")
xs = [D for D in sorted(other) if lo <= D <= hi]
ax.plot(xs, [other[D] for D in xs], color=CO, lw=1.1, marker="o", ms=2.4, zorder=2,
        label="best of every other run and version")
xs = sorted(this)
ax.plot(xs, [this[D] for D in xs], color=CT, lw=1.4, marker="o", ms=3.0, zorder=3, label=f"this run ({TAG})")
pp = [(D, c) for D, c in pub.items() if lo <= D <= hi]
if pp:
    ax.scatter(*zip(*pp), marker="^", s=34, color=INK, zorder=4, label="published")
ax.set_ylabel("C (Euler's 41 = 3.32)", color=INK)
ax.set_title(TITLE, color=INK, fontsize=12.5, loc="left")
ax.legend(loc="upper left", fontsize=8, frameon=False)

both = [D for D in xs if D in other]
diff = [this[D] - other[D] for D in both]
bx.bar(both, diff, width=0.8, color=[UP if d > 1e-9 else DOWN for d in diff], zorder=2)
bx.axhline(0, color=MUTED, lw=0.8)
bx.set_ylabel("this run − best other", color=INK, fontsize=9)
up, down = sum(d > 1e-9 for d in diff), sum(d < -1e-9 for d in diff)
bx.text(0.01, 0.95, f"higher at {up} sizes, lower at {down}, equal at {len(diff) - up - down}", transform=bx.transAxes,
        fontsize=8.5, color=MUTED, va="top")
for a in (ax, bx):
    a.grid(True, color=GRID, lw=0.7)
    a.set_axisbelow(True)
    for s in ("top", "right"):
        a.spines[s].set_visible(False)
    for s in ("left", "bottom"):
        a.spines[s].set_color(MUTED)
    a.tick_params(colors=MUTED)
bx.set_xlabel("number of digits of A", color=INK)
fig.text(0.01, 0.005, "C is the product over primes below 10^8. Above 12 digits each value is the best found in the time "
         "given, not a complete search. The band is a model, not a bound.", fontsize=7.5, color=MUTED)
fig.tight_layout(rect=(0, 0.03, 1, 1))
out = os.path.join(ROOT, "paper", "figures", f"run_{TAG}.png")
fig.savefig(out)
print("wrote", out)
