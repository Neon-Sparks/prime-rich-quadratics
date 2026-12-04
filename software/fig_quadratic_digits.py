"""Round 58: the picture of the best C found for n^2 + n + A at each number of digits of A, 2 to 200.

  python software/fig_quadratic_digits.py      -> paper/figures/fig_quadratic_digits.png
"""
import json
import os

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402

import _paths

ROOT = _paths.ROOT
d = json.load(open(os.path.join(ROOT, "results", "quadratic_digits.json"), encoding="utf-8"))
S = {int(k): v for k, v in d["sizes"].items() if v.get("best")}

INK, MUTED, GRID = "#1e242b", "#59636e", "#e3e0d8"
COL = {"every odd A of this size": "#2a78d6", "sweep": "#1baf7a", "forced": "#eb6834"}
NAME = {"every odd A of this size": "complete search (2 to 12 digits)", "sweep": "sweep (13 to 19 digits)",
        "forced": "forced search, 2 minutes a size (20 to 200)"}

fig, ax = plt.subplots(figsize=(10, 5.6), dpi=150)
Ds = sorted(S)
ax.plot(Ds, [S[D]["best"][0]["C_1e8"] for D in Ds], color="#b9c3cc", lw=1.2, zorder=1)
for m in COL:
    xs = [D for D in Ds if S[D]["method"] == m]
    ax.scatter(xs, [S[D]["best"][0]["C_1e8"] for D in xs], s=16, color=COL[m], zorder=3, label=NAME[m],
               edgecolors="white", linewidths=0.4)

# our own longer searches of round 3 (ten minutes each)
ours = [(69, 5.84198), (182, 6.29257)]
ax.scatter([x for x, y in ours], [y for x, y in ours], s=60, facecolors="none", edgecolors="#6250d6", lw=1.6, zorder=4,
           label="our round 3 searches, 10 minutes each")
for x, y in ours:
    ax.annotate(f"{y:.3f}", (x, y), xytext=(6, 6), textcoords="offset points", fontsize=8.5, color="#6250d6")
# published positive-A values, Jacobson and Williams 2003, placed at the digits of the discriminant
pub = [(20, 5.3670819), (30, 5.24106505), (40, 5.46609410), (59, 5.48239469), (70, 5.53388912)]
ax.scatter([x for x, y in pub], [y for x, y in pub], marker="^", s=42, color=INK, zorder=4,
           label="published, Jacobson & Williams 2003 (x = digits of the discriminant)")

ax.set_xlabel("number of digits of A", color=INK)
ax.set_ylabel("C (Euler's 41 = 3.32)", color=INK)
ax.set_title("The richest n² + n + A found for each size of A", color=INK, fontsize=13, loc="left")
ax.set_xlim(0, 203)
ax.grid(True, color=GRID, lw=0.7)
ax.set_axisbelow(True)
for s in ("top", "right"):
    ax.spines[s].set_visible(False)
for s in ("left", "bottom"):
    ax.spines[s].set_color(MUTED)
ax.tick_params(colors=MUTED)
ax.legend(loc="lower right", fontsize=8.5, frameon=False)
fig.text(0.01, 0.005, "C is the product over primes below 10^8. Only 2 to 12 digits are complete searches; above that it is the best found in the time given.",
         fontsize=8, color=MUTED)
fig.tight_layout(rect=(0, 0.03, 1, 1))
out = os.path.join(ROOT, "paper", "figures", "fig_quadratic_digits.png")
fig.savefig(out)
print("wrote", out)
