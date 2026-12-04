"""Independent check of a formula's density constant C in plain Python (no GPU code).

  python software/check_constant.py A [LIMIT]     A may be negative (n^2 + n - |A|); LIMIT defaults to 1e6
"""
import math
import sys
import _paths


def chi(a, p):
    d = (1 - 4 * a) % p
    return 0 if d == 0 else (1 if pow(d, (p - 1) // 2, p) == 1 else -1)


def main():
    a = int(sys.argv[1])
    limit = int(float(sys.argv[2])) if len(sys.argv) > 2 else 10 ** 6
    sieve = bytearray([1]) * (limit + 1)
    total, missed = 0.0, []
    for p in range(3, limit + 1, 2):
        if sieve[p]:
            sieve[p * p::2 * p] = bytearray(len(sieve[p * p::2 * p]))
            c = chi(a, p)
            if c != -1 and len(missed) < 6:
                missed.append(p)
            total += math.log1p(-c / (p - 1))
    print(f"A has {len(str(abs(a)))} digits; C over odd primes below {limit:.0e} = {math.exp(total):.5f}; "
          f"first primes not dodged: {missed}")


if __name__ == "__main__":
    main()
