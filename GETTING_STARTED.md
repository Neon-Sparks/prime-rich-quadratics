# Getting started

How to run the search for prime-rich formulas n² + n + A on your own computer, with the control panel.

## What you need

| | needed for | notes |
|---|---|---|
| Windows 10 or 11 | everything | Linux and macOS: see [Without the bat file](#without-the-bat-file) |
| [Python](https://www.python.org/downloads/) 3.11 or later | everything | tested with 3.13. When installing, tick **"Add python.exe to PATH"** |
| numpy, matplotlib | everything | installed for you by `start_panel.bat` |
| NVIDIA graphics card, recent driver | running searches and self-tests | any card of the last few years; tested on an RTX 4070 |
| cupy (`cupy-cuda12x[ctk]`) | running searches and self-tests | about 1 to 2 GB to download; `start_panel.bat` offers to install it |
| cypari (optional) | exact C from the class number | `pip install cypari` |

Without a graphics card you can still check any formula and browse all the results; only searching needs the card.

## 1. Get the files

Either click **Code → Download ZIP** on the [GitHub page](https://github.com/Neon-Sparks/prime-rich-quadratics) and
unzip it, or with Git:

    git clone https://github.com/Neon-Sparks/prime-rich-quadratics.git

## 2. Start the panel

Double-click **`start_panel.bat`** in the folder.

The first time, it checks for Python and the packages and asks before installing anything. Then it starts the
panel and your browser opens at `http://127.0.0.1:8797/`. The panel runs only on your own computer; nothing is
sent anywhere.

Keep the black window open while you use the panel. Closing it, or pressing Ctrl+C in it, stops the panel and any
search it is running.

Options can be added after the file name in a terminal, for example a different port, or no browser:

    start_panel.bat --port 9000
    start_panel.bat --no-browser

## 3. Using the panel

**Check a formula.** Type any A (it may be negative, for n² + n − A) and get its constant C, how many digits it
has, and which small primes it fails to avoid. Optionally count the primes it actually gives for n below 1,000,
10,000 or 100,000, against the number C predicts. Euler's 41 gives C = 3.32; the best 19-digit formula found here,
7973353767905339111, gives 5.44.

**Results by size.** The best C found at each number of digits from 2 to 150, with the published values and the
expected top of a complete search (a model), as a chart and a table. Every A can be copied.

**Run a search** (graphics card):
1. Choose a version. Each is kept and can still be run; version 3 is the most developed in the panel.
2. Press **Default** to fill in the settings that version's main run used, then change what you like. Each setting
   shows its range and a short explanation when you point at it. The most useful ones:
   - **From / To (digits):** which sizes of A to search, done in order.
   - **Minutes per size:** search time at each size from 20 digits (smaller sizes are searched completely, which
     takes seconds to a few minutes).
   - **Starting seed:** which numbers are searched at 20 digits and more. A new seed searches new numbers; the same
     seed and settings repeat a search exactly. Write down your seed if you find something good.
3. Press **Run**. **Abort** stops it at once; sizes already finished are kept.

Each run is saved in `panel_runs/`: a `.json` file with the best formula at each size, and a plain-text report with,
for each size, A in full, C measured three ways, a prime count, the comparison with the published value and with
our best, the settings and the time taken. The report grows on screen as the run goes.

How long it takes: about the minutes per size you set, plus up to a minute of refining, for each size from 20
digits. For example sizes 20 to 75 at 3 minutes take about 3 hours.

**Self-tests.** Each version's engine compared with a slow, simple check on small cases. Run these first on a new
computer: if they pass, the card and cupy are working.

## Without the bat file

From the project folder, in a terminal:

    pip install -r requirements.txt
    python panel/panel.py

The search programs also run without the panel, for example:

    python software/check_constant.py 7973353767905339111                     # C of one formula (no card needed)
    python software/quadratic_digits_v3.py run 20 40 3 --shortlist 50000      # sizes 20 to 40, 3 minutes each, new seed
    python software/gpu_quadratics_soft.py selftest                           # version 3's self-test

See the [README](README.md) for what each program does.

## If something goes wrong

| what you see | what to do |
|---|---|
| "Python was not found" | install Python and tick "Add python.exe to PATH", then run the bat file again |
| an error mentioning `nvrtc`, `CUDA` or `cudaErrorInsufficientDriver` | update the NVIDIA driver; if it persists, install NVIDIA's CUDA Toolkit 12 |
| "no CUDA-capable device" | the computer has no NVIDIA card, or it is disabled; searches cannot run, the rest works |
| "survivor buffer too small" | lower the sweep mask depth setting, or leave it blank |
| the browser does not open | open the address printed in the black window yourself |
| the port is busy | the panel picks another one and prints it, or use `--port 9000` |
| Windows asks about the firewall | the panel listens only on your own computer (127.0.0.1); you can refuse network access |

If you find a formula with a higher C than the one in [`results/quadratic_record.md`](results/quadratic_record.md)
at its size, the report in `panel_runs/` has everything needed to check it.
