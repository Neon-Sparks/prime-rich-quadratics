"""Prints the best C at each number of digits of A, from the record (quadratic_record.py), to copy, and rewrites
results/quadratic_best_by_digits.tsv.

  python software/best_table.py
"""
import os

import _paths
import quadratic_record as qr

rec = qr.build()
qr.write(rec)
print(open(os.path.join(qr.RES, "quadratic_best_by_digits.tsv"), encoding="utf-8").read(), end="")
