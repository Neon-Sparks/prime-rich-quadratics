# Prime-rich quadratics

Which formula n² + n + A gives the most primes, for each number of digits of A?

Euler's n² + n + 41 is the famous example. How rich in primes such a formula is, in the long run, is measured by
its Hardy–Littlewood constant C: on average it gives C times as many primes as random odd numbers of the same size
(its values are always odd). Euler's 41 has C = 3.3198. This project searches, size by size, for the A with the largest C, using an
NVIDIA graphics card, and keeps every result with the seed that found it, so anyone can repeat it.

**Status (5 December 2026): searching is finished.** The write-up is
[`paper/Prime_rich_quadratics_paper.pdf`](paper/Prime_rich_quadratics_paper.pdf) (Word version:
[`paper/Prime_rich_quadratics_paper.docx`](paper/Prime_rich_quadratics_paper.docx)): the methods, the checks, the
comparison with published values and the full table. Every best value in the table below is verified (a proven
range for C at all 152 sizes, none outside it), and from 2 to 36 digits the exact C is computed from the class number.

## Results

The full table is [`results/quadratic_record.md`](results/quadratic_record.md): the best A at each size from 2 to
150 digits (and 181 to 183), its C, the seed and program version that found it, a proven range for C, and, where
computed, the exact C from the class number. The same table as tab-separated values, for spreadsheets, is
[`results/quadratic_best_by_digits.tsv`](results/quadratic_best_by_digits.tsv); both are written by the same program
every time the record is updated.

<!-- table:start -->
| digits of A | our best C | published best C (A > 0) | ours minus published | found by | source of the published value |
|---|---|---|---|---|---|
| 13 | 4.8634109 | 4.8634109 (the same A) | 0 | version 1, main run | Fung & Williams 1990; Jacobson 1995 |
| 14 | **5.0475780** | 4.9711959 | +0.0764 | version 1, main run | Fung & Williams 1990; Jacobson 1995 |
| 15 | **5.1428904** | 5.0978921 | +0.0450 | version 1, main run | Fung & Williams 1990; Jacobson 1995 |
| 16 | **5.2241725** | 4.9753684 | +0.2488 | version 1, main run | Jacobson 1995; Jacobson & Williams 2003 |
| 17 | **5.2515054** | 5.0766794 | +0.1748 | version 4, seed 50671445 | Jacobson 1995; Jacobson & Williams 2003 |
| 18 | 5.2765336 | 5.2765336 (the same A) | 0 | version 1, main run | Jacobson 1995; Jacobson & Williams 2003 |
| 19 | **5.4415815** | 5.3670819 | +0.0745 | version 2, rerun target | Jacobson 1995; Jacobson & Williams 2003 |
| 29 | **5.5306419** | 5.07451231 | +0.4561 | version 1, main run | Jacobson & Williams 2003 |
| 30 | **5.5025902** | 5.24106505 | +0.2615 | version 1, main run | Jacobson & Williams 2003 |
| 39 | **5.6834** | 5.4660941 | +0.2173 | version 3, seed 152877702 | Jacobson & Williams 2003 |
| 48 | **5.6922** | 5.3702415 | +0.3220 | version 4, seed 779808561 | Jacobson & Williams 2003 |
| 49 | **5.7345** | 5.19553338 | +0.5389 | version 4, seed 779808561 | Jacobson & Williams 2003 |
| 59 | **5.7871** | 5.48239469 | +0.3047 | version 4, seed 779808561 | Jacobson & Williams 2003 |
| 68 | **5.8148** | 5.38920304 | +0.4256 | version 4, seed 50671445 | Jacobson & Williams 2003 |
| 69 | **5.8420** | 5.41351382 | +0.4285 | round 3, 10-minute search | Jacobson & Williams 2003 |
| 70 | **5.8172** | 5.53388912 | +0.2833 | version 3, seed 152877702 | Jacobson & Williams 2003 |
| 71 | **5.8388** | 5.4432556 | +0.3955 | version 4, seed 779808561 | Jacobson & Williams 2003 |
<!-- table:end -->

Values to seven decimals at 36 digits and below are exact, from the class number; the others are the product over
primes below 10⁸, accurate to about three or four decimals. Published values are on the same scale (the OEIS uses
twice this scale).

![Our best C at each size of A, coloured by the program that found it, with the published values](paper/figures/fig_quadratic_digits.png)

Each run also has its own graph in [`paper/figures/`](paper/figures/) (`run_seed….png`): that run against our best
from every other run and the published values.

The 19-digit formula:

    n² + n + 7973353767905339111      class number h = 271,570,852     C = 5.4415815

gives 25,273 primes for n below 100,000 (each proven: every value is below 2⁶⁴, where the test used is proven
exact), against about 2,300 for random numbers of the same size and 25,006 predicted by its C
([`results/quadratic_19digit_count.json`](results/quadratic_19digit_count.json), from `software/count_19digit.py`).

What these results are not:
- **Not complete searches above 12 digits.** From 2 to 12 digits every odd A was tried, and the results agree with
  OEIS [A331940](https://oeis.org/A331940). Above that, each value is the best found in the time given (2 or 3
  minutes a size); a better A may exist. "Best we found", not "the best there is".
- **Not like for like at every size.** At 29, 49, 68 and 71 digits the published values are for prime D only, a
  restricted class.
- **Not new mathematics.** The constant, the search ideas (making the values avoid small primes) and the
  verification methods are all from the literature. What is ours is the programs and the numbers they found.

## How sure are the values?

- **Proven range (every size; a new best formula is verified each time the record is updated).** [`software/verify_best.py`](software/verify_best.py) proves that C lies in a
  narrow range, using all primes below 10⁹ and the bound of te Riele and Williams (2003, formula 3-2), a form of
  Bach's. It assumes the Riemann hypothesis for the one L-function of the formula, the kind of statement reported
  proven (checked in Lean) on 20 November 2026; that proof has no journal account yet. Seconds per formula. Widths:
  ±0.05% at 19 digits, ±0.16% at 69, ±0.35% at 150.
- **Exact value (2 to 36 digits).** [`software/certify.py`](software/certify.py) computes the class number h with
  PARI (`quadclassunit`, which assumes GRH, the same kind of assumption as the published values; Shanks' method
  agrees wherever it runs) and from it the exact C. Every exact value lies inside its proven range. Above about 40
  digits this becomes slow (hours to weeks), so it is left for later.

## The programs

All in [`software/`](software/). Each version is kept and can still be run.

| version | search engine | driver | what changed |
|---|---|---|---|
| 1 | `gpu_quadratics.py` | `quadratic_digits.py` | every odd A at 2 to 12 digits; sweeps at 13 to 19; above that, A forced to avoid every prime up to a bound, then filtered on the card |
| 2 | `gpu_quadratics_focus.py` | `quadratic_digits_v2.py` | only the part of each progression that has the right number of digits; 1.1 to 2.9 times faster, same results |
| 3 | `gpu_quadratics_soft.py` | `quadratic_digits_v3.py` | "soft" filters: one miss allowed among the last few filter primes, scored exactly; a fresh, recorded seed for every run |
| 4 | `gpu_quadratics_budget.py` | `quadratic_digits_v4.py` | a penalty budget: any misses whose combined cost stays below a set share of C; at 2%, three runs from 13 to 75 digits (seeds 819237001, 779808561 and 50671445) beat our earlier best at 20, 16 and 16 of 56 sizes from 20 digits up; the third also doubled the sweeps at 13 to 19 digits (`--sweep-budget`, `--sweep-shortlist`: twice as many A through the filter), which found a better A at 17 digits; a last run widened them to four times the pool and found nothing more |

The last run (seed 697398253) then used version 1 again with a new seed (`quadratic_digits.py run D1 D2 2 --seed S|new`,
added for it), 2 minutes a size: higher than our best at 5 of the 24 sizes it reached (20, 23, 37, 38 and 43 digits)
before searching was stopped at 43 digits.

Other tools: `quadratic_record.py` (builds the record), `verify_best.py` and `bach_bound.py` (proven ranges),
`certify.py` and `certify_best.py` (class numbers), `check_constant.py` (C of any A), `ceiling_quadratic.py` (the
expected top of a complete search, a model; no longer drawn in the graphs, as the results above 19 digits do not follow it), `fig_quadratic_run.py` and `fig_quadratic_methods.py` (graphs).

Every run adds a line to [`results/quadratic_runs_ledger.txt`](results/quadratic_runs_ledger.txt) with its seed and
settings. The same seed and settings search the same numbers.

### Running it

**Quick start on Windows:** double-click `start_panel.bat`. It checks for Python and the packages, offers to install
what is missing, and opens the control panel in your browser. Step-by-step instructions, requirements and
troubleshooting: [`GETTING_STARTED.md`](GETTING_STARTED.md).

Tested with Python 3.13 and CuPy 14. Needs an NVIDIA graphics card with CUDA, and `pip install numpy cupy-cuda12x matplotlib`
(plus `cypari` for class numbers). Examples, from this folder:

    python software/quadratic_digits_v3.py run 20 40 3 --shortlist 50000      # sizes 20 to 40, 3 minutes each, new seed
    python software/quadratic_digits_v4.py run 20 40 3 --budget 0.01          # version 4
    python software/check_constant.py 7973353767905339111                     # C of one formula (processor only)
    python software/verify_best.py                                            # proven ranges for new best formulas
    python software/quadratic_record.py                                       # rebuild the record table

Searches below 20 digits do not depend on the seed; from 20 digits up a new seed searches new numbers.

### Control panel

`start_panel.bat` (or `python panel/panel.py`) opens a page in your browser to check any formula, browse the results, and run a search
with any version (1 to 3 so far), with a Default button for each version's main-run settings, Run, Abort, and a
text report of every run. See [`panel/README.md`](panel/README.md).

## Record of tests

[`TESTS.md`](TESTS.md) holds every test as it was written down before it was run, with what would count as a pass,
and the results afterwards, including the failures and the places where the prediction was wrong.

## Sources

- G. H. Hardy and J. E. Littlewood (1923), Conjecture F.
- K. S. Fung and H. C. Williams (1990), Math. Comp. 55; M. J. Jacobson Jr., MSc thesis, University of Manitoba
  (1995); M. J. Jacobson Jr. and H. C. Williams (2003), Math. Comp. 72, 499–519.
- H. te Riele and H. C. Williams (2003), Experimental Math. 12, 99–113.
- OEIS [A331940](https://oeis.org/A331940) (H. Pfoertner, J. H. Glickman).
- PARI/GP (class groups), CuPy (graphics card).

## Licence

GPL-3.0. See [`LICENSE`](LICENSE).
