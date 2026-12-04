"""Round 58: the verdicts of tests 68A to 68D from results/quadratic_digits.json, and the picture's data.

  python software/check_round58.py        prints the verdicts and writes them into the results file
"""
import json
import math
import os
import subprocess
import sys

import _paths

ROOT = _paths.ROOT
RES = os.path.join(ROOT, "results", "quadratic_digits.json")
OEIS = [1, 11, 17, 41, 21377, 27941, 41537, 55661, 115721, 239621, 247757, 49840601, 80144501, 87759167,
        94014647, 138337217, 160834691, 246576371, 390033857, 398878547, 482535941, 606622397, 640552931,
        757566701, 854032997, 1616420411, 1655941871, 3860549081, 5384581877, 11410046357, 21072785801,
        21425625701, 26853927251, 3314787117221]          # A331940, b-file read 2026-12-03 (complete to 4.15e12)
ROUND2 = 7973353767905339111


def plain_c(a):
    out = subprocess.run([sys.executable, os.path.join(ROOT, "software", "check_constant.py"), str(a)],
                         capture_output=True, text=True).stdout
    return float(out.split("= ")[1].split(";")[0])


def main():
    d = json.load(open(RES, encoding="utf-8"))
    S = {int(k): v for k, v in d["sizes"].items()}
    best = {D: (int(r["best"][0]["A"]), r["best"][0]) for D, r in S.items() if r.get("best")}
    DMAX = max(best)            # the user stopped the run at 150 digits (4 Dec); registered for 200
    v = {"run_stopped_at": DMAX}

    # 68A (i): against the OEIS records
    rows, ok = [], True
    for D in range(2, 13):
        last = max(a for a in OEIS if a < 10 ** D)
        a, b = best[D]
        if len(str(last)) == D:
            good = a == last
            rows.append({"digits": D, "record": last, "ours": a, "same": good})
        else:
            c_last = plain_c(last)
            good = b["C_1e6"] < c_last
            rows.append({"digits": D, "record_shorter": last, "record_C_1e6": c_last, "ours_C_1e6": b["C_1e6"], "below": good})
        ok &= good
    i_ok = ok
    # (ii): the sweep at 10, 11, 12 against the complete search
    sc = d.get("sweep_check", {})
    ii = {D: (sc.get(str(D), {}).get("best") or [{}])[0].get("A") == str(best[D][0]) for D in (10, 11, 12)}
    ii_ok = all(ii.values()) and len(sc) == 3
    # (iii): plain Python at six sizes
    iii = {}
    for D in (2, 11, 19, 50, 100, DMAX):
        if D in best:
            pc = plain_c(best[D][0])
            iii[D] = {"plain_python": pc, "card": round(best[D][1]["C_1e6"], 5), "same": abs(pc - best[D][1]["C_1e6"]) < 0.000051}
    iii_ok = len(iii) == 6 and all(x["same"] for x in iii.values())
    v["68A"] = {"pass": i_ok and ii_ok and iii_ok, "i": rows, "ii": ii, "iii": iii}

    # 68B
    a19, b19 = best.get(19, (None, {}))
    v["68B"] = {"pass": a19 == ROUND2 or b19.get("C_1e8", 0) > 5.44158, "A": str(a19), "C_1e8": b19.get("C_1e8")}

    # 68C
    unstable = [D for D, (a, b) in best.items()
                if max(b["C_1e6"], b["C_1e7"], b["C_1e8"]) / min(b["C_1e6"], b["C_1e7"], b["C_1e8"]) - 1 > 0.001]
    outside = [D for D, (a, b) in best.items() if "count_z" in b and abs(b["count_z"]) > 3]
    counted = sum("count_z" in b for a, b in best.values())
    v["68C"] = {"pass": not unstable and counted == DMAX - 1 and len(outside) <= 2, "unstable": unstable,
                "outside_3_sd": outside, "counted": counted,
                "largest_z": max((abs(b["count_z"]), D) for D, (a, b) in best.items() if "count_z" in b) if counted else None}

    # 68D
    missing = [D for D in range(2, DMAX + 1) if D not in best or len(str(best[D][0])) != D]
    v["68D"] = {"pass": not missing, "missing": missing}

    d["verdicts"] = v
    json.dump(d, open(RES, "w", encoding="utf-8"), indent=1)
    for k, x in v.items():
        if not isinstance(x, dict):
            continue
        print(k, "PASS" if x["pass"] else "FAIL", {kk: vv for kk, vv in x.items() if kk not in ("pass", "i")})
    for r in v["68A"]["i"]:
        print("  ", r)


if __name__ == "__main__":
    main()
