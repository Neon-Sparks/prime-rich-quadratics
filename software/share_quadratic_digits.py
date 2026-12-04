"""Round 58: the plain list for sharing (best known to us at each size), from results/quadratic_digits.json.

  python software/share_quadratic_digits.py   -> results/quadratic_digits_share_so_far.txt
"""
import json
import os

import _paths

ROOT = _paths.ROOT
d = json.load(open(os.path.join(ROOT, "results", "quadratic_digits.json"), encoding="utf-8"))
S = {int(k): v for k, v in d["sizes"].items() if v.get("best")}
EARLIER = {19: (5.4416, "7973353767905339111", "earlier search, certified"),
           69: (5.8420, "103475563514804804043134778389755166858052043658154740914966895410781", "earlier 10-minute search")}
r3 = json.load(open(os.path.join(ROOT, "results", "gpu_forced401_seed0.json"), encoding="utf-8"))
EARLIER[182] = (6.29257, None, "earlier 10-minute search")

HEAD = """PRIME-RICH FORMULAS n² + n + A, ONE FOR EACH SIZE OF A (results so far, {date})

What this is:
Euler's famous formula n² + n + 41 gives a prime for n = 0 to 39, and keeps giving far more primes than usual after that. Swap 41 for another number A and you get a different formula. Some As give many more primes than others.

How "prime-rich" a formula is can be measured by one number, C (the Hardy–Littlewood constant). C says how many times more primes the formula gives than an ordinary run of numbers. Euler's 41 has C = 3.32. Higher is better.

We searched for the A with the highest C at each length of A, from 2 digits up to 200, using a graphics card (RTX 4070) and our own search program. The list below is the best we have at each length so far.

- 2 to 12 digits: every possible A was checked, so these are the proven best. They agree with the OEIS list A331940.
- 13 digits and up: the best found in about 2 minutes of searching per size, not proven best. Where an earlier, longer search of ours did better, that one is shown.
- Above 12 digits, every value is equal to or higher than the best published value we could find (Fung & Williams 1990; Jacobson & Williams 2003, which reaches 71 digits). Nothing is published above 71 digits as far as we could find.
- C is the product over all primes below 100 million (good to about 3 decimal places).

digits | C | A
"""


def main():
    import datetime
    lines = [HEAD.format(date=datetime.date.today().strftime("%-d %b %Y") if os.name != "nt" else datetime.date.today().strftime("%#d %b %Y"))]
    for D in sorted(S):
        b = S[D]["best"][0]
        c, a, note = b["C_1e8"], b["A"], ""
        if D in EARLIER and EARLIER[D][0] > c:
            c, a2, note = EARLIER[D]
            if a2 is None:                                   # look the A up in the round 3 file
                a2 = max((x for x in r3.get("candidates", []) if int(x["digits"]) == D), key=lambda x: x["C_1e8"], default={}).get("A")
            if a2 is None:
                c, note = b["C_1e8"], ""
            else:
                a, note = a2, f" ({note})"
        lines.append(f"{D} | {c:.4f} | {a}{note}")
    last = max(S)
    if last < 200:
        lines.append(f"\n({last + 1} to 200 digits still running.)")
    out = os.path.join(ROOT, "results", "quadratic_digits_share_so_far.txt")
    open(out, "w", encoding="utf-8").write("\n".join(lines) + "\n")
    print("wrote", out, "up to", last, "digits")


if __name__ == "__main__":
    main()
