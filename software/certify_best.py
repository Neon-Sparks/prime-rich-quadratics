"""Certify the best formula at each size by its class number, on the processor, while the card runs.
Smallest sizes first; each result is saved the moment it is done (results/quadratic_certified.json), so stopping
loses only the jobs in progress. After each pass it rebuilds the record and certifies any new best formula, until
nothing up to MAX_DIGITS is left. Worker processes run at below-normal priority so the card's run is not slowed.

  python software/certify_best.py MAX_DIGITS [WORKERS]
"""
import ctypes
import datetime
import json
import os
import sys
import time
from multiprocessing import Pool

import _paths
import quadratic_record as qr

sys.path.insert(0, os.path.join(_paths.ROOT, "checks"))
CERT = qr.CERT


def init():
    try:
        k = ctypes.windll.kernel32
        k.SetPriorityClass(k.GetCurrentProcess(), 0x4000)  # below normal
    except Exception:
        pass
    from cypari import pari
    pari.allocatemem(10 ** 9)


def job(a):
    import certify
    r = certify.certify(int(a), check_small=True)
    return a, r


def load():
    return json.load(open(CERT, encoding="utf-8")) if os.path.exists(CERT) else {}


def save(c):
    with open(CERT + ".tmp", "w", encoding="utf-8") as f:
        json.dump(c, f, indent=1)
    for _try in range(120):  # Windows refuses the swap while another program is reading the file
        try:
            os.replace(CERT + ".tmp", CERT)
            break
        except PermissionError:
            time.sleep(0.5)
    else:
        os.replace(CERT + ".tmp", CERT)


def todo(maxd):
    rec, cert = qr.build(), load()
    return [(int(D), v["best"]["A"]) for D, v in rec.items()
            if v["best"] and int(D) <= maxd and v["best"]["A"] not in cert]


def main():
    maxd = int(sys.argv[1])
    workers = int(sys.argv[2]) if len(sys.argv) > 2 else 8
    with Pool(workers, initializer=init) as pool:
        while True:
            jobs = sorted(todo(maxd))
            if not jobs:
                break
            print(f"{len(jobs)} to certify, sizes {jobs[0][0]} to {jobs[-1][0]}", flush=True)
            for a, r in pool.imap_unordered(job, [a for _, a in jobs]):
                c = load()
                bad = r["h_shanks"] is not None and r["h_shanks"] != r["h"]
                c[a] = {"digits": len(a), "h": r["h"], "class_group": r["class_group"], "h_shanks": r["h_shanks"],
                        "L1": r["L1"], "C_exact": round(r["C_class_number"], 7), "C_product_1e7": r["C_product_1e7"],
                        "method": "class number by PARI quadclassunit" + (", checked by qfbclassno (Shanks)"
                                                                          if r["h_shanks"] is not None else ""),
                        "assumption": "GRH (PARI's quadclassunit)", "mismatch": bad,
                        "seconds": round(r["seconds"], 1), "date": datetime.date.today().isoformat()}
                save(c)
                qr.write(qr.build())
                print(f"{len(a):>3} digits: h = {r['h']:,}  C = {r['C_class_number']:.7f}  "
                      f"({r['seconds']:.1f}s){'  SHANKS MISMATCH' if bad else ''}", flush=True)
    print("ALL DONE", flush=True)


if __name__ == "__main__":
    main()
