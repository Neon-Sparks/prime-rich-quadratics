"""Certify the density constant C of n^2 + n + A (A > 0) through the class number.

  C = (2/3) / L(1, chi_D)  x  product over odd p of (1 - chi/(p-1)) / (1 - chi/p),   D = 1 - 4A
  L(1, chi_D) = pi * h(D) / sqrt|D|          (class number formula, D < -4)

The product converges like sum 1/p^2, so primes up to 10^7 leave an error below 1e-8.
h(D) comes from PARI's class group routine (quadclassunit), which assumes GRH.
Needs: pip install cypari.

  python software/certify.py A [A ...]
"""
import math
import sys
import time

from cypari import pari
import _paths

P_MAX = 10 ** 7


def odd_primes(limit):
    sieve = bytearray([1]) * (limit + 1)
    for p in range(3, limit + 1, 2):
        if sieve[p]:
            sieve[p * p::2 * p] = bytearray(len(sieve[p * p::2 * p]))
            yield p


def certify(a, check_small=True):
    d = 1 - 4 * a
    assert a > 0 and d % 8 == 5, "needs odd A > 0"
    t0 = time.perf_counter()
    clg = pari(f"quadclassunit({d})")
    h = int(clg[0])
    cyc = [int(x) for x in clg[1]]
    secs = time.perf_counter() - t0
    h2 = int(pari(f"qfbclassno({d})")) if check_small and len(str(-d)) <= 22 else None
    l1 = float(pari(f"Pi*{h}/sqrt({-d})"))
    corr = plain = 0.0
    for p in odd_primes(P_MAX):
        r = d % p
        chi = 0 if r == 0 else (1 if pow(r, (p - 1) // 2, p) == 1 else -1)
        corr += math.log1p(-chi / (p - 1)) - math.log1p(-chi / p)
        plain += math.log1p(-chi / (p - 1))
    c = (2 / 3) / l1 * math.exp(corr)
    return {"A": a, "D_digits": len(str(-d)), "h": h, "class_group": cyc, "h_shanks": h2,
            "L1": l1, "C_class_number": c, "C_product_1e7": math.exp(plain), "seconds": secs}


if __name__ == "__main__":
    pari.allocatemem(2 * 10 ** 9)
    for arg in sys.argv[1:]:
        r = certify(int(arg))
        agree = "" if r["h_shanks"] is None else (
            "  (Shanks method agrees)" if r["h_shanks"] == r["h"] else f"  (Shanks method gives {r['h_shanks']}: MISMATCH)")
        print(f"A = {r['A']}  ({len(str(r['A']))} digits)")
        print(f"  class number h = {r['h']}{agree}; class group {r['class_group']}; {r['seconds']:.1f}s")
        print(f"  L(1,chi) = {r['L1']:.10f}")
        print(f"  C from class number = {r['C_class_number']:.7f}   (plain product to 1e7: "
              f"{r['C_product_1e7']:.5f}, difference {abs(r['C_class_number'] / r['C_product_1e7'] - 1):.1e})",
              flush=True)
