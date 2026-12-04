"""The versions of the search the panel can run, and the settings each one lets you change. Data only: no imports
from software/, so the panel's server can read it without touching the graphics card.

Every default is exactly what that version's main run used. Only settings that can be changed without editing
software/ are listed: the runner (panel/run_search.py) passes them to the driver's own functions.

To add a version: add one entry to VERSIONS (and any new settings to SETTINGS), one branch in run_search.py's
load_driver() and run_one(), and any new flag in its argument list. See the "later version goes here" comments.
"""

# Every setting the panel knows. "flag" is the runner's command-line option. "optional": blank means "the driver's own
# choice" and the option is left out of the command.
SETTINGS = {
    "digits_from": {"label": "From (digits)", "kind": "int", "min": 2, "max": 150, "flag": "--from",
                    "help": "The first number of digits of A to search."},
    "digits_to": {"label": "To (digits)", "kind": "int", "min": 2, "max": 150, "flag": "--to",
                  "help": "The last number of digits. Sizes are done in order, one after another."},
    "minutes": {"label": "Minutes per size", "kind": "float", "min": 0.1, "max": 600, "flag": "--minutes",
                "help": "Search time at each size from 20 digits. Smaller sizes are searched completely, so this does not apply to them."},
    "seed": {"label": "Starting seed", "kind": "int", "min": 0, "max": 1000000000, "flag": "--seed",
             "help": "The forced search (20 digits and more) runs progressions numbered from this seed. Another seed searches other numbers; the same seed repeats a search exactly. Our runs' seeds are in results/quadratic_runs_ledger.txt."},
    "keep_top": {"label": "Best kept per batch", "kind": "int", "min": 50, "max": 3000, "flag": "--keep-top",
                 "help": "How many of the highest first-pass scores the card keeps from each batch (forced search, and a sweep with a mask depth set)."},
    "shortlist": {"label": "Shortlist for refining", "kind": "int", "min": 100, "max": 50000, "flag": "--shortlist",
                  "help": "At most this many candidates of the right size go on to the exact constant (13 digits and more). More is slower."},
    "mask_to": {"label": "Sweep mask depth", "kind": "int", "min": 60, "max": 20000, "flag": "--mask-to", "optional": True,
                "help": "13 to 19 digits only. Blank: the driver's own filter primes (as the main run). A number: filter primes only up to it, "
                        "so fewer A are struck out early and more are scored. Too shallow can overfill the card's buffer."},
    "soft_last": {"label": "Soft filter primes", "kind": "int", "min": 0, "max": 10, "flag": "--soft-last",
                  "help": "A candidate may miss at most one of the last N filter primes; the one it misses is counted exactly "
                          "in its score. 0 = version 2's hard filters."},
    "to_1e7": {"label": "Of those, measured to 10^7", "kind": "int", "min": 5, "max": 100000, "flag": "--to-1e7",
               "help": "How many of the best at 10^6 go on to the product over primes to 10^7 (version 2: 400)."},
    "to_1e8": {"label": "Of those, measured to 10^8", "kind": "int", "min": 5, "max": 10000, "flag": "--to-1e8",
               "help": "How many of the best at 10^7 go on to the product over primes to 10^8 (version 2: 40)."},
    # A later version adds its new settings here (each with its own runner flag).
}

VERSIONS = [
    {
        "id": "v1",
        "number": 1,
        "name": "Version 1 (round 58)",
        "driver": "software/quadratic_digits.py",
        "results": "quadratic_digits.json",
        "engine": "software/gpu_quadratics.py",
        "selftest": "software/gpu_quadratics.py",
        "description": (
            "The first search for the best A at each size. 2 to 12 digits: every odd A of that size is scored. "
            "13 to 19 digits: every A below a primorial that dodges the small primes is swept. 20 digits and more: "
            "A is built to dodge every prime up to a bound, and the card searches for a fixed time. The best "
            "candidates are refined with the exact constant over primes to 10^6, 10^7 and 10^8. The main run used "
            "2 minutes a size, seed 0, sizes 2 to 150."),
        "settings": ["digits_from", "digits_to", "minutes", "seed", "keep_top", "shortlist"],
        "defaults": {"digits_from": 2, "digits_to": 150, "minutes": 2.0, "seed": 0, "keep_top": 300, "shortlist": 20000},
    },
    {
        "id": "v2",
        "number": 2,
        "name": "Version 2 (round 59, focused)",
        "driver": "software/quadratic_digits_v2.py",
        "results": "quadratic_digits_v2.json",
        "engine": "software/gpu_quadratics_focus.py",
        "selftest": "software/gpu_quadratics_focus.py",
        "description": (
            "The same search as version 1, with the focused engine (sieve version 2.1): it skips the parts of the "
            "search whose A would have the wrong number of digits, so more of the time goes to the wanted size. "
            "Configurations, seeds, time per size and refining are the same as version 1, so the two can be "
            "compared size by size. It can also sweep 13 to 19 digits with shallower masks. The main run used "
            "2 minutes a size, seed 0, sizes 2 to 150, and the driver's own masks."),
        "settings": ["digits_from", "digits_to", "minutes", "seed", "keep_top", "shortlist", "mask_to"],
        "defaults": {"digits_from": 2, "digits_to": 150, "minutes": 2.0, "seed": 0, "keep_top": 300, "shortlist": 20000,
                     "mask_to": None},
    },
    {
        "id": "v3",
        "number": 3,
        "name": "Version 3 (round 60, soft filters)",
        "driver": "software/quadratic_digits_v3.py",
        "engine": "software/gpu_quadratics_soft.py",
        "selftest": "software/gpu_quadratics_soft.py",
        "results": "quadratic_digits_v3.json",
        "description": (
            "Version 2 plus soft filters (a formula may fail one of the last few filter primes, which is then "
            "counted exactly in its score), a bigger shortlist, and wider searches at 13 to 19 digits. Each winner "
            "also records which soft prime it missed and where it ranked at each step of refining. The main run "
            "uses 3 minutes a size, seed 0, sizes 2 to 150."),
        "settings": ["digits_from", "digits_to", "minutes", "seed", "soft_last", "shortlist", "to_1e7", "to_1e8",
                     "keep_top", "mask_to"],
        "defaults": {"digits_from": 2, "digits_to": 150, "minutes": 3.0, "seed": 0, "soft_last": 4, "shortlist": 100000,
                     "to_1e7": 2000, "to_1e8": 200, "keep_top": 300, "mask_to": None},
        # the same setting, described as this version uses it
        "overrides": {
            "shortlist": {"label": "Candidates measured exactly to 10^6", "max": 1000000,
                          "help": "How many candidates with the right number of digits go on to the exact product over "
                                  "primes to 10^6 (version 2: 20,000). At 2 to 12 digits, also how many the complete search keeps."},
            "keep_top": {"help": "How many of the highest first-pass scores the card keeps from each batch (forced search, 20 digits and more)."},
        },
    },
    # A later version goes here: one entry like the ones above (with "settings", "defaults" and any "overrides"),
    # then one branch in run_search.py's load_driver() and run_one().
]


BY_ID = {v["id"]: v for v in VERSIONS}


def setting(spec, key):
    """A setting as the version describes it: SETTINGS[key] with the version's overrides."""
    return dict(SETTINGS[key], **(spec.get("overrides") or {}).get(key, {}))


def specs(spec):
    return {k: setting(spec, k) for k in spec["settings"]}
