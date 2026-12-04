"""The picture of our best C for n^2 + n + A at each number of digits of A, drawn from the record
(results/quadratic_record.json, every version and run), coloured by which program found it, with the published
positive-A values placed at the digits of their A. Round 58 drew version 1 only; since round 61 it draws the record.

  python software/fig_quadratic_digits.py      -> paper/figures/fig_quadratic_digits.png
"""
import json
import os

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402

import _paths

ROOT = _paths.ROOT
REC = json.load(open(os.path.join(ROOT, "results", "quadratic_record.json"), encoding="utf-8"))
S = {int(k): v for k, v in REC.items()}

INK, MUTED, GRID = "#1e242b", "#59636e", "#e3e0d8"


def group(f):
    if f.startswith("version 4"):
        return "version 4 (penalty budget)"
    if f.startswith("version 3"):
        return "version 3 (soft filters)"
    if f.startswith("version 2"):
        return "version 2"
    if f.startswith("round 3"):
        return "round 3, 10-minute searches"
    return "version 1"


COL = {"version 1": "#2a78d6", "version 2": "#1baf7a", "version 3 (soft filters)": "#eb6834",
       "version 4 (penalty budget)": "#a23b5b", "round 3, 10-minute searches": "#6250d6"}

fig, ax = plt.subplots(figsize=(10, 5.6), dpi=150)
Ds = sorted(D for D in S if D <= 150)
ax.plot(Ds, [S[D]["best"]["C_1e8"] for D in Ds], color="#b9c3cc", lw=1.2, zorder=1)
for g, col in COL.items():
    xs = [D for D in sorted(S) if group(S[D]["best"].get("found_by", "")) == g]
    if xs:
        ax.scatter(xs, [S[D]["best"]["C_1e8"] for D in xs], s=16, color=col, zorder=3, edgecolors="white",
                   linewidths=0.4, label=f"{g} ({len(xs)} size{'s' if len(xs) > 1 else ''})")
pub = [(D, S[D]["published"]["C"]) for D in sorted(S) if S[D].get("published") and D >= 13]
ax.scatter([x for x, y in pub], [y for x, y in pub], marker="^", s=40, color=INK, zorder=4,
           label="published (Fung & Williams 1990, Jacobson 1995, Jacobson & Williams 2003)")
ax.set_xlabel("number of digits of A", color=INK)
ax.set_ylabel("C (Euler's 41 = 3.32)", color=INK)
ax.set_title("Our richest n² + n + A for each size of A, by the program that found it", color=INK, fontsize=13,
             loc="left")
ax.set_xlim(0, 186)
ax.grid(True, color=GRID, lw=0.7)
ax.set_axisbelow(True)
for s in ("top", "right"):
    ax.spines[s].set_visible(False)
for s in ("left", "bottom"):
    ax.spines[s].set_color(MUTED)
ax.tick_params(colors=MUTED)
ax.legend(loc="lower right", fontsize=8.5, frameon=False)
fig.text(0.01, 0.005, "C is the product over primes below 10^8 (exact from the class number up to 36 digits).\nOnly 2 to "
         "12 digits are complete searches; above that it is the best found in the time given.", fontsize=8, color=MUTED)
fig.tight_layout(rect=(0, 0.05, 1, 1))
out = os.path.join(ROOT, "paper", "figures", "fig_quadratic_digits.png")
fig.savefig(out)
print("wrote", out)
