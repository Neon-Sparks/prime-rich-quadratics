# Control panel

A page in your web browser for trying the quadratic-constant software. It runs on this computer only (127.0.0.1).

Start it from the project folder:

    python panel/panel.py

It opens the browser at `http://127.0.0.1:8797/` (or another free port if that one is taken; the address is printed).
Keep the window open while you use the panel; closing it, or Ctrl+C, also ends a run in progress.
Options: `--port N`, `--no-browser`.

## What it offers

- **Check a formula**: type A (positive or negative) and get C for n² + n + A, the number of digits, the first
  primes the formula does not dodge, and optionally a count of the primes for n below 1,000, 10,000 or 100,000
  compared with the count C predicts. Processor only (`panel/check_formula.py`).
- **Results by size**: for 2 to 150 digits, the best C from version 1 (`results/quadratic_digits.json`), version 2
  and its reruns (`results/quadratic_digits_v2.json`), the published values (`results/round58_published.md`) and
  the expected-maximum model (`results/quadratic_ceiling.json`), as a chart and a table. Every A can be copied.
- **Run a search** on the graphics card:
  - choose the version (version 1, round 58; version 2, round 59, focused; version 3, round 60, soft filters).
    Every version is kept and can be run.
  - change the settings that version allows: sizes from / to, minutes per size, starting seed, best kept per batch,
    shortlist for refining; for versions 2 and 3 the sweep mask depth (13 to 19 digits); for version 3 also the
    number of soft filter primes and how many candidates go on to 10^7 and 10^8. Each setting shows its range.
  - **Default** fills in the settings that version's main run used. Versions 1 and 2: 2 minutes a size, seed 0,
    sizes 2 to 150, 300 kept per batch, a shortlist of 20,000, the driver's own masks. Version 3: 3 minutes a
    size, seed 0, sizes 2 to 150, 4 soft filter primes, 100,000 measured to 10^6, 2,000 to 10^7, 200 to 10^8,
    300 kept per batch, the driver's own masks.
  - **Run** starts it; **Abort** ends it and every process it started. Sizes are done in order.
  - after each size, the best is saved at once to `panel_runs/<run name>.json` (an abort keeps the sizes already
    done) and a section is added to the plain-text report `panel_runs/<run name>.txt`: A in full, digits, C to
    10^6, 10^7 and 10^8 and whether they agree to within 0.01, C to 10^6 again in plain Python, the first primes
    not dodged (for version 3 also the soft prime missed and the ranks while refining), a count of primes for n below 100,000 against the expected count, the comparison with the
    published value and with our earlier best at that size, the method, and the time. The report has a header
    with the version, the settings, the date and the command. The panel shows the report as it grows, and lists
    earlier runs with a button to view each report.
- **Self-tests** of each version's engine.

## Files

- `panel.py`: the server (standard library only; it never imports cupy; every heavy job is a separate process).
- `panel.html`: the page (no outside files).
- `versions.py`: the list of versions and their settings and defaults (data only).
- `run_search.py`: runs a range of sizes with a version's own driver functions and writes the run's files and report.
  `python panel/run_search.py --report-only 30` builds the report for the best A already in
  `results/quadratic_digits.json` at 30 digits, without the graphics card (`--source v2` or `--source v3` for the
  other versions' files).
- `known.py`: reads the published values and our earlier results.
- `check_formula.py`: the processor-only check of one formula.

## Adding a version

Add one entry to `VERSIONS` in `versions.py` (and any new settings to `SETTINGS`, with a command-line flag), then
one branch in `load_driver()` and `run_one()` in `run_search.py`, and the new flag in its argument list. The places
are marked "a later version goes here". A version can describe a shared setting in its own words ("overrides"). The page builds its form from `versions.py`, so it needs no change.

Needs Python 3 with numpy; searches and self-tests also need an NVIDIA card with cupy. The prime count uses gmpy2
when it is installed, otherwise a Miller-Rabin test.
