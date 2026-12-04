"""Counts the primes among n^2 + n + 7973353767905339111 for n below 100,000 and files the result
(results/quadratic_19digit_count.json). Every value is below 2^64, where the BPSW test used here (gmpy2.is_prime)
is known to make no mistakes, so each prime counted is proven. Compared with the count expected for random odd
numbers of the same size and with the count the constant C predicts.

  python software/count_19digit.py
"""
import json
import math
import os
import time

import gmpy2

import _paths

A = 7973353767905339111
N = 100_000
C_EXACT = 5.4415815                       # from the class number h = 271,570,852 (TESTS.md, test 70L)

t0 = time.perf_counter()
assert (N - 1) ** 2 + (N - 1) + A < 2 ** 64
primes = [n for n in range(N) if gmpy2.is_prime(n * n + n + A)]
# Hardy-Littlewood on this scale (Euler's 41 = 3.3197732, half the OEIS scale): expected count = 2C * sum 1/log(value).
# Random numbers of the same size (all of them, odd and even): sum 1/log(value).
base = sum(1 / math.log(n * n + n + A) for n in range(N))
res = {"A": str(A), "n_below": N, "primes": len(primes), "first_20_n": primes[:20],
       "largest_value_below_2_64": True, "test": "gmpy2.is_prime (BPSW), exact below 2^64",
       "expected_random_same_size": round(base, 1), "expected_from_C": round(2 * C_EXACT * base, 1),
       "C_from_count": round(len(primes) / (2 * base), 4), "seconds": round(time.perf_counter() - t0, 1)}
path = os.path.join(_paths.ROOT, "results", "quadratic_19digit_count.json")
with open(path, "w", encoding="utf-8") as f:
    json.dump(res, f, indent=1)
print(json.dumps(res, indent=1))
