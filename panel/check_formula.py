"""Check one formula n^2 + n + A on the processor (no graphics card). Used by the control panel; also runs alone.

  python panel/check_formula.py A [--limit 1e6] [--count N]

C is the Hardy-Littlewood constant on the project's scale (Euler's A = 41 gives 3.3197732): the product over odd
primes p below LIMIT of (1 - chi(p)/(p - 1)), chi(p) = Legendre symbol of 1 - 4A mod p, the same product as
software/check_constant.py. With --count N it also counts the primes among n^2 + n + A for n = 0 .. N-1 and compares
with the count C predicts. Prints one JSON line.
"""
import argparse
import json
import math
import sys
import time

SMALL = [3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37]
MR_BASES = (2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37)      # certain below 3.3e24, a probable prime above
SURE_BELOW = 3317044064679887385961981


def chi(a, p):
    d = (1 - 4 * a) % p
    return 0 if d == 0 else (1 if pow(d, (p - 1) // 2, p) == 1 else -1)


def constant(a, limit):
    """C over odd primes below limit, the first primes p for which n^2 + n + A is sometimes divisible by p."""
    sieve = bytearray([1]) * (limit + 1)
    total, missed = 0.0, []
    for p in range(3, limit + 1, 2):
        if sieve[p]:
            sieve[p * p::2 * p] = bytearray(len(sieve[p * p::2 * p]))
            c = chi(a, p)
            if c != -1 and len(missed) < 6:
                missed.append(p)
            total += math.log1p(-c / (p - 1))
    return math.exp(total), missed


def small_primes(limit):
    s = bytearray([1]) * (limit + 1)
    s[0:2] = b"\x00\x00"
    for i in range(2, int(limit ** 0.5) + 1):
        if s[i]:
            s[i * i::i] = bytearray(len(s[i * i::i]))
    return [i for i in range(limit + 1) if s[i]]


TRIAL = small_primes(1000)
TRIAL_PROD = math.prod(TRIAL)


def is_prime(n):
    if n < 2:
        return False
    if n <= TRIAL[-1]:
        return n in TRIAL
    if math.gcd(n, TRIAL_PROD) != 1:
        return False
    d, s = n - 1, 0
    while d % 2 == 0:
        d //= 2
        s += 1
    for b in MR_BASES:
        x = pow(b, d, n)
        if x in (1, n - 1):
            continue
        for _ in range(s - 1):
            x = x * x % n
            if x == n - 1:
                break
        else:
            return False
    return True


def count(a, n_max):
    found, expected_sum, largest = 0, 0.0, 0
    first_run, in_run = 0, True
    for n in range(n_max):
        v = n * n + n + a
        if v > 2:
            expected_sum += 1 / math.log(v)
        if is_prime(v):
            found += 1
            if in_run:
                first_run += 1
        else:
            in_run = False
        largest = max(largest, v)
    return found, expected_sum, first_run, largest


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("A")
    ap.add_argument("--limit", default="1e6")
    ap.add_argument("--count", type=int, default=0)
    q = ap.parse_args(argv)
    a = int(q.A)
    limit = int(float(q.limit))
    t0 = time.perf_counter()
    out = {"A": str(a), "digits": len(str(abs(a))), "negative": a < 0, "limit": limit, "even": a % 2 == 0}
    if a % 2 == 0:
        # n^2 + n is always even, so every value is even: at most the value 2 can be prime.
        out.update(C=0.0, first_primes_not_dodged=[2])
    else:
        c, missed = constant(a, limit)
        out.update(C=c, first_primes_not_dodged=missed)
    out["seconds_C"] = round(time.perf_counter() - t0, 2)
    if q.count > 0:
        t1 = time.perf_counter()
        found, e, run, largest = count(a, q.count)
        out.update(count_n=q.count, primes_found=found, expected_sum=e, expected_from_C=2 * out["C"] * e,
                   random_same_size=e, C_from_count=(found / e / 2) if e else None, first_run=run,
                   all_certain=largest < SURE_BELOW, seconds_count=round(time.perf_counter() - t1, 2))
    print(json.dumps(out))
    return 0


if __name__ == "__main__":
    sys.exit(main())
