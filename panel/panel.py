"""A control panel in the browser for the quadratic-constant software: python panel/panel.py

This computer only (127.0.0.1). The server uses the Python standard library only. It never imports cupy and never
touches the graphics card itself: checking a formula is a short child process on the processor
(panel/check_formula.py), and a search or a self-test is a child process run with an argument list (never a shell
string). One graphics-card run at a time, with a stop button. Searches started here are saved in panel_runs/, never
in results/.

  python panel/panel.py [--port N] [--no-browser]

API (JSON):
  GET  /api/ping
  GET  /api/state                      the graphics card, and the run going now or last
  GET  /api/results                    every size: version 1, version 2, reruns, published, model; panel runs
  GET  /api/versions                   the versions and their settings (panel/versions.py)
  GET  /api/report?name=NAME           the text report of a panel run
  POST /api/check    {A, limit, count}  check one formula (processor only)
  POST /api/search   {version: "v1", settings: {...}, dry_run}
  POST /api/selftest {version, dry_run}
  POST /api/stop     {}
"""
import argparse
import atexit
import collections
import json
import math
import os
import re
import subprocess
import sys
import threading
import time
import webbrowser
from http.server import BaseHTTPRequestHandler, ThreadingHTTPServer
from urllib.parse import parse_qs, urlparse

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import known  # noqa: E402  (standard library only)
import versions  # noqa: E402  (data only)

APP = "quadratics-panel-1"
HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(HERE)                                   # the project folder: cwd of every command
PAGE = os.path.join(HERE, "panel.html")
RESULTS = os.path.join(ROOT, "results")
SOFTWARE = os.path.join(ROOT, "software")
RUNS = os.path.join(ROOT, "panel_runs")                        # searches started from the panel go here only
WIN = os.name == "nt"
PY = sys.executable
NO_WINDOW = {"creationflags": 0x08000000} if WIN else {}       # CREATE_NO_WINDOW for the short helper
DEFAULT_PORT = 8797

PORT = DEFAULT_PORT
JOB = None
PROC = None
LOCK = threading.Lock()
CHECK_SEM = threading.Semaphore(2)
_gpu_cache = {"t": 0.0, "v": None}


# ---------------------------------------------------------------- checking what comes in ----------
def blank(v):
    return v is None or (isinstance(v, str) and v.strip() == "")


def as_int(v, what, lo, hi):
    if isinstance(v, bool) or blank(v):
        return None, f"{what} must be a whole number."
    if isinstance(v, float) and v.is_integer():
        v = int(v)
    if isinstance(v, str):
        s = v.strip().replace(",", "").replace("_", "").replace(" ", "")
        if not re.fullmatch(r"[+-]?\d{1,12}", s):
            return None, f"{what} must be a whole number, written with digits only."
        v = int(s)
    if not isinstance(v, int):
        return None, f"{what} must be a whole number."
    if v < lo or v > hi:
        return None, f"{what} must be from {lo:,} to {hi:,}."
    return v, None


def as_float(v, what, lo, hi):
    try:
        x = None if isinstance(v, bool) else float(str(v).strip().replace(",", ""))
    except ValueError:
        x = None
    if x is None or not math.isfinite(x):
        return None, f"{what} must be a number, such as 2 or 0.5."
    if x < lo or x > hi:
        return None, f"{what} must be from {lo:g} to {hi:g}."
    return x, None


def read_a(v):
    if isinstance(v, int) and not isinstance(v, bool):
        v = str(v)
    if not isinstance(v, str) or not v.strip():
        return None, "Type a whole number A, for example 41."
    s = v.strip().replace(",", "").replace("_", "").replace(" ", "")
    if not re.fullmatch(r"[+-]?\d{1,400}", s):
        return None, "A must be a whole number written with digits only (a minus sign in front is allowed), at most 400 digits."
    a = int(s)
    if a == 0:
        return None, "A = 0 gives n² + n, which is never prime for n > 1. Try another A."
    return a, None


# ---------------------------------------------------------------- the graphics card ----------
def gpu():
    if time.time() - _gpu_cache["t"] < 5 and _gpu_cache["v"]:
        return _gpu_cache["v"]
    v = {"found": False}
    try:
        r = subprocess.run(["nvidia-smi", "--query-gpu=name,memory.total,memory.used,utilization.gpu",
                            "--format=csv,noheader,nounits"], capture_output=True, text=True, timeout=10, **NO_WINDOW)
        line = r.stdout.strip().splitlines()[0] if r.returncode == 0 and r.stdout.strip() else ""
        parts = [p.strip() for p in line.split(",")]
        if len(parts) == 4:
            v = {"found": True, "name": parts[0], "memory_mb": int(float(parts[1])), "used_mb": int(float(parts[2])),
                 "load": int(float(parts[3]))}
    except (OSError, subprocess.SubprocessError, ValueError, IndexError):
        pass
    _gpu_cache.update(t=time.time(), v=v)
    return v


# ---------------------------------------------------------------- check a formula (processor) ----------
def check_formula(body):
    a, err = read_a(body.get("A"))
    if err:
        return None, err
    limit = str(body.get("limit") or "1e6")
    if limit not in ("1e6", "1e7"):
        return None, "Choose primes up to one million (1e6) or ten million (1e7)."
    n, err = as_int(body.get("count") if not blank(body.get("count")) else 0, "The count", 0, 100000)
    if err:
        return None, err
    if n not in (0, 1000, 10000, 100000):
        return None, "Choose how many values to count: none, 1,000, 10,000 or 100,000."
    args = [PY, os.path.join(HERE, "check_formula.py"), str(a), "--limit", limit]
    if n:
        args += ["--count", str(n)]
    with CHECK_SEM:
        try:
            r = subprocess.run(args, capture_output=True, text=True, encoding="utf-8", errors="replace", cwd=ROOT,
                               timeout=600, env=dict(os.environ, PYTHONIOENCODING="utf-8"), **NO_WINDOW)
        except subprocess.TimeoutExpired:
            return None, "The check took longer than 10 minutes and was ended. Try a smaller count."
    for line in reversed(r.stdout.splitlines()):
        if line.startswith("{"):
            res = json.loads(line)
            res["command"] = show_cmd(args)
            return res, None
    tail = (r.stderr or r.stdout).strip().splitlines()[-1:] or ["no answer"]
    return None, "The check could not be run: " + tail[0]


# ---------------------------------------------------------------- results ----------
load_json, first_best, published = known.load_json, known.first_best, known.published
RUN_NAME = re.compile(r"^[A-Za-z0-9_.-]{1,100}$")


def list_panel_runs():
    """Every run saved in panel_runs/, newest first, with the best at each size and its report file."""
    out = []
    if not os.path.isdir(RUNS):
        return out
    busy = os.path.normcase(JOB["out_file"]) if (JOB and JOB["status"] == "running" and JOB.get("out_file")) else None
    for n in os.listdir(RUNS):
        p = os.path.join(RUNS, n)
        if not n.endswith(".json") or os.path.normcase(p) == busy:
            continue                                       # the file of the run going now is left alone (Windows)
        try:
            with open(p, encoding="utf-8") as f:
                d = json.load(f)
        except (OSError, ValueError):
            continue                                       # a file being replaced at this moment: next time
        meta = d.get("panel") or {}
        sizes = []
        for D, rec in sorted((d.get("sizes") or {}).items(), key=lambda kv: int(kv[0])):
            b = first_best(rec)
            sizes.append({"digits": int(D), "best": b})
        name = n[:-5]
        out.append({"name": name, "version": meta.get("version"), "version_name": meta.get("name"),
                    "settings": meta.get("settings"), "started": meta.get("started"), "finished": meta.get("finished"),
                    "report_only": meta.get("report_only"), "sizes": sizes, "failed": sorted(int(k) for k in (d.get("failed") or {})),
                    "has_report": os.path.exists(os.path.join(RUNS, name + ".txt")), "mtime": os.path.getmtime(p)})
    out.sort(key=lambda r: r["mtime"], reverse=True)
    return out


def read_report(name, limit=400_000):
    if not isinstance(name, str) or not RUN_NAME.fullmatch(name):
        return None
    p = os.path.join(RUNS, name + ".txt")
    try:
        with open(p, encoding="utf-8", errors="replace") as f:
            t = f.read(limit + 1)
    except OSError:
        return None
    return t if len(t) <= limit else t[:limit] + "\n... (cut here; the whole report is in the file)"


def results():
    v1 = load_json("quadratic_digits.json") or {}
    v2 = load_json("quadratic_digits_v2.json") or {}
    v3 = load_json("quadratic_digits_v3.json") or {}
    ceil = load_json("quadratic_ceiling.json") or {}
    pub = published()
    sizes = set()
    for src in (v1.get("sizes"), v2.get("sizes"), v3.get("sizes"), ceil.get("sizes")):
        if isinstance(src, dict):
            sizes |= {int(k) for k in src if str(k).isdigit()}
    reruns = {}
    for label, group in (("v2", v2.get("reruns")), ("v3", v3.get("runs"))):
        if isinstance(group, dict):
            reruns.update({f"{label} {tag}": recs for tag, recs in group.items()})
    for tag in reruns.values():
        if isinstance(tag, dict):
            sizes |= {int(k) for k in tag if str(k).isdigit()}
    sizes |= set(pub)
    rows = []
    for D in sorted(x for x in sizes if 2 <= x <= 150):
        k = str(D)
        rr = []
        for tag, recs in reruns.items():
            b = first_best(recs.get(k)) if isinstance(recs, dict) else None
            if b:
                rr.append(dict(b, tag=tag))
        rr.sort(key=lambda b: -(b["C"] or 0))
        m = (ceil.get("sizes") or {}).get(k)
        rows.append({"digits": D, "v1": first_best((v1.get("sizes") or {}).get(k)),
                     "v2": first_best((v2.get("sizes") or {}).get(k)), "v3": first_best((v3.get("sizes") or {}).get(k)),
                     "reruns": rr,
                     "published": pub.get(D),
                     "model": {x: m.get(x) for x in ("p10", "median", "p90")} if isinstance(m, dict) else None})
    return {"rows": rows, "model_text": ceil.get("model"), "v1_minutes": v1.get("minutes_per_forced_size"),
            "v2_minutes": v2.get("minutes_per_forced_size"), "runs_folder": RUNS}


# ---------------------------------------------------------------- runs on the graphics card ----------
def show_cmd(args):
    shown = ["python"] + [os.path.relpath(a, ROOT).replace("\\", "/") if os.path.isabs(a) and a.startswith(ROOT) else a
                          for a in args[1:]]
    return " ".join(f'"{a}"' if " " in a else a for a in shown)


def new_job(kind, title, args, extra=None):
    j = {"id": time.strftime("%Y%m%d-%H%M%S"), "kind": kind, "title": title, "command": show_cmd(args), "argv": args,
         "status": "running", "phase": "Starting", "started": time.strftime("%Y-%m-%d %H:%M:%S"), "t0": time.time(),
         "ended": None, "seconds": 0, "log": collections.deque(maxlen=400), "exit_code": None, "stopped": False,
         "outcome": None, "out_file": None, "pid": None, "sizes_done": [], "report_name": None}
    if extra:
        j.update(extra)
    return j


RX_SIZE = re.compile(r"^size (\d+): searching")
RX_SECTION = re.compile(r"^---- (\d+) digits ----")
RX_A = re.compile(r"^A = (-?\d+)$")
RX_C8 = re.compile(r"^C over primes to 10\^8: ([\d.]+)")
RX_SELF = re.compile(r"^SELFTEST (PASS|FAIL)")


def take_line(j, s):
    s = s.rstrip()
    if s.startswith("loading"):
        j["phase"] = "Loading the search"
    elif RX_SIZE.match(s):
        D = int(RX_SIZE.match(s).group(1))
        j["current"] = D
        n = j.get("digits_to", D) - j.get("digits_from", D) + 1
        k = D - j.get("digits_from", D) + 1
        j["phase"] = f"Searching at {D} digits (size {k} of {n})"
    elif "checking and counting on the processor" in s:
        j["phase"] = f"Checking and counting at {j.get('current')} digits (processor)"
    elif RX_SECTION.match(s):
        j["_section"] = {"digits": int(RX_SECTION.match(s).group(1))}
    elif RX_A.match(s) and j.get("_section"):
        j["_section"]["A"] = RX_A.match(s).group(1)
    elif RX_C8.match(s) and j.get("_section"):
        sec = dict(j.pop("_section"), C=float(RX_C8.match(s).group(1)))
        j["sizes_done"].append(sec)
    elif s.startswith("Nothing with this number of digits") or s.startswith("The search at this size ended with an error"):
        sec = j.pop("_section", None)
        if sec:
            j["sizes_done"].append(dict(sec, A=None, C=None, note=s))
    elif s.startswith("finished:"):
        j["outcome"] = "All sizes done."
    elif RX_SELF.match(s):
        j["outcome"] = "Self-test " + ("passed" if RX_SELF.match(s).group(1) == "PASS" else "FAILED")
    elif j["kind"] == "selftest" and s.startswith("["):
        j["phase"] = "Testing"


def reader(p, j):
    try:
        for line in p.stdout:
            with LOCK:
                j["log"].append(line.rstrip("\r\n"))
                try:
                    take_line(j, line)
                except Exception:
                    pass
    finally:
        code = p.wait()
        with LOCK:
            j["exit_code"] = code
            j["ended"] = time.strftime("%Y-%m-%d %H:%M:%S")
            j["seconds"] = time.time() - j["t0"]
            if j["stopped"]:
                j["status"], j["phase"] = "stopped", "Stopped"
                j["outcome"] = "Aborted by you." + (" The sizes finished before the abort are kept in the run's files and report." if j["kind"] == "search" else "")
            elif code == 0:
                j["status"], j["phase"] = "finished", "Finished"
            else:
                j["status"], j["phase"] = "failed", "Ended with an error"
                last = [x for x in j["log"] if x.strip()][-1:] or ["(no output)"]
                j["outcome"] = j.get("outcome") or last[0]


def running():
    return JOB is not None and JOB["status"] == "running"


def launch(j, args):
    global JOB, PROC
    env = dict(os.environ, PYTHONIOENCODING="utf-8", PYTHONUNBUFFERED="1")
    kw = {} if WIN else {"start_new_session": True}
    p = subprocess.Popen(args, cwd=ROOT, stdout=subprocess.PIPE, stderr=subprocess.STDOUT, stdin=subprocess.DEVNULL,
                         text=True, encoding="utf-8", errors="replace", env=env, **kw)
    j["pid"] = p.pid
    JOB, PROC = j, p
    threading.Thread(target=reader, args=(p, j), daemon=True).start()


def kill_tree(pid):
    if WIN:
        subprocess.run(["taskkill", "/PID", str(int(pid)), "/T", "/F"], capture_output=True, timeout=60, **NO_WINDOW)
    else:
        import signal
        try:
            os.killpg(int(pid), signal.SIGKILL)
        except OSError:
            pass


BUSY = "A run is already going on the graphics card. Stop it, or wait for it to finish, before starting another."


def read_version(v):
    """"v1", "1" or 1 -> the version's entry in panel/versions.py."""
    s = str(v).strip().lower() if v is not None and not isinstance(v, bool) else ""
    if s and not s.startswith("v"):
        s = "v" + s
    return versions.BY_ID.get(s)


def read_settings(spec, given):
    """The chosen version's settings, checked against panel/versions.py. Blank means the version's default, except
    for an optional setting, where blank means the driver's own choice. Returns (settings, error)."""
    given = given if isinstance(given, dict) else {}
    o = {}
    for k in spec["settings"]:
        s, v = versions.setting(spec, k), given.get(k)
        if blank(v):
            o[k] = None if s.get("optional") else spec["defaults"][k]
            continue
        if s["kind"] == "float":
            o[k], err = as_float(v, s["label"], s["min"], s["max"])
        else:
            o[k], err = as_int(v, s["label"], s["min"], s["max"])
        if err:
            return None, err
    unknown = [k for k in given if k not in spec["settings"] and not blank(given.get(k))]
    if unknown:
        return None, f"{spec['name']} has no setting " + ", ".join(unknown) + "."
    if o["digits_from"] > o["digits_to"]:
        return None, "The first size must not be larger than the last."
    if "to_1e8" in o and not o["to_1e8"] <= o["to_1e7"] <= o["shortlist"]:
        sp = versions.specs(spec)
        return None, f"The refining steps must narrow: {sp['to_1e8']['label']} <= {sp['to_1e7']['label']} <= {sp['shortlist']['label']}."
    return o, None


def size_seconds(spec, D, o):
    """A rough time for one size, from the version's own main run where it has one."""
    rec = ((load_json(spec.get("results", "")) or {}).get("sizes") or {}).get(str(D))
    if not isinstance(rec, dict):
        rec = ((load_json("quadratic_digits.json") or {}).get("sizes") or {}).get(str(D))
    count = 5 + D / 10                                     # the processor checks and count after each size
    if D <= 19:
        return ((rec or {}).get("total_seconds") or 60) + count
    return o["minutes"] * 60 + 20 + count


def search_plan(body):
    """Checks the choices and builds the argument list. Returns (plan, error)."""
    spec = read_version(body.get("version"))
    if not spec:
        return None, "Choose a version: " + ", ".join(v["id"] for v in versions.VERSIONS) + "."
    o, err = read_settings(spec, body.get("settings"))
    if err:
        return None, err
    name = f"{spec['id']}_{o['digits_from']}-{o['digits_to']}digits_" + time.strftime("%Y%m%d_%H%M%S")
    args = [PY, "-u", os.path.join(HERE, "run_search.py"), "--version", str(spec["number"])]
    for k in spec["settings"]:
        if o[k] is not None:
            v = o[k]
            args += [versions.setting(spec, k)["flag"], f"{v:g}" if isinstance(v, float) else str(v)]
    args += ["--name", name]
    D1, D2 = o["digits_from"], o["digits_to"]
    parts = []
    if D1 <= 12:
        parts.append(f"{D1} to {min(D2, 12)} digits: every odd A of the size is scored (complete)")
    if D2 >= 13 and D1 <= 19:
        parts.append(f"{max(D1, 13)} to {min(D2, 19)} digits: a sweep below a primorial (complete"
                     + (f"; masks to {o['mask_to']}" if o.get("mask_to") else "") + ")")
    if D2 >= 20:
        parts.append(f"{max(D1, 20)} to {D2} digits: forced search, {o['minutes']:g} minutes a size, progressions from seed {o['seed']}")
    secs = sum(size_seconds(spec, D, o) for D in range(D1, D2 + 1))
    hrs = secs / 3600
    how_long = (f"Roughly {max(1, round(secs / 60))} minute{'s' if round(secs / 60) > 1 else ''}" if hrs < 1.5 else f"Roughly {hrs:.1f} hours") + \
        f" for {D2 - D1 + 1} size{'s' if D2 > D1 else ''} (from the main runs' times; the card's speed depends on what else it is doing)."
    differs = [versions.setting(spec, k)["label"] for k in spec["settings"] if o[k] != spec["defaults"][k]]
    return {"version": spec["id"], "settings": o, "argv": args, "command": show_cmd(args), "name": name,
            "out_file": os.path.join(RUNS, name + ".json"), "method": "; ".join(parts), "how_long": how_long,
            "differs_from_default": differs}, None


def start_search(body):
    plan, err = search_plan(body)
    if err:
        return None, err
    if body.get("dry_run") is True:
        return dict(plan, dry_run=True), None
    if running():
        return None, BUSY
    os.makedirs(RUNS, exist_ok=True)
    o = plan["settings"]
    spec = versions.BY_ID[plan["version"]]
    j = new_job("search", f"{spec['name']}: {o['digits_from']} to {o['digits_to']} digits", plan["argv"],
                {"out_file": plan["out_file"], "method": plan["method"], "how_long": plan["how_long"],
                 "digits_from": o["digits_from"], "digits_to": o["digits_to"], "report_name": plan["name"]})
    with LOCK:
        if running():
            return None, BUSY
        launch(j, plan["argv"])
    return {"id": j["id"], "command": j["command"], "name": plan["name"]}, None


def start_selftest(body):
    spec = read_version(body.get("version"))
    if not spec:
        return None, "Choose a version: " + ", ".join(v["id"] for v in versions.VERSIONS) + "."
    args = [PY, "-u", os.path.join(ROOT, *spec["selftest"].split("/")), "selftest"]
    if body.get("dry_run") is True:
        return {"dry_run": True, "version": spec["id"], "argv": args, "command": show_cmd(args)}, None
    if running():
        return None, BUSY
    j = new_job("selftest", f"Self-test of the {spec['name']} engine", args)
    with LOCK:
        if running():
            return None, BUSY
        launch(j, args)
    return {"id": j["id"], "command": j["command"]}, None


def stop_run():
    j, p = JOB, PROC
    if not (j and p and j["status"] == "running"):
        return None, "Nothing is running."
    j["stopped"] = True
    j["phase"] = "Stopping"
    kill_tree(p.pid)
    try:
        p.wait(timeout=60)
    except subprocess.TimeoutExpired:
        return None, "The run did not stop within a minute. Close the panel's window to end it."
    for _ in range(50):
        if j["status"] != "running":
            break
        time.sleep(0.1)
    return {"stopped": True}, None


def job_view(j):
    if j is None:
        return None
    with LOCK:
        v = {k: val for k, val in j.items() if k not in ("log", "argv", "t0", "_section")}
        v["log"] = list(j["log"])[-40:]
        v["sizes_done"] = list(j.get("sizes_done") or [])
    if j.get("report_name"):
        v["report"] = read_report(j["report_name"])
    v["seconds"] = (time.time() - j["t0"]) if j["status"] == "running" else j["seconds"]
    if v.get("out_file"):
        v["out_name"] = os.path.relpath(v["out_file"], ROOT).replace("\\", "/")
        v.pop("out_file")
    return v


# ---------------------------------------------------------------- the web server ----------
class Handler(BaseHTTPRequestHandler):
    server_version = "quadratics-panel"
    sys_version = ""

    def log_message(self, *a):
        pass

    def send(self, code, data, ctype="application/json; charset=utf-8"):
        body = data if isinstance(data, bytes) else json.dumps(data).encode("utf-8")
        self.send_response(code)
        self.send_header("Content-Type", ctype)
        self.send_header("Content-Length", str(len(body)))
        self.send_header("Cache-Control", "no-store")
        self.send_header("X-Content-Type-Options", "nosniff")
        self.send_header("X-Frame-Options", "DENY")
        self.send_header("Referrer-Policy", "no-referrer")
        if ctype.startswith("text/html"):
            self.send_header("Content-Security-Policy", "default-src 'self'; style-src 'unsafe-inline'; script-src 'unsafe-inline'; "
                                                        "connect-src 'self'; img-src 'self' data:; frame-ancestors 'none'")
        self.end_headers()
        self.wfile.write(body)

    def refuse(self, code, text):
        self.send(code, {"ok": False, "error": text})

    def checked(self):
        host = (self.headers.get("Host") or "").strip().lower()
        if not re.fullmatch(r"(127\.0\.0\.1|localhost)(:\d+)?", host):
            self.refuse(403, "This panel only answers to 127.0.0.1 or localhost.")
            return False
        origin = self.headers.get("Origin")
        if origin is not None and origin not in (f"http://127.0.0.1:{PORT}", f"http://localhost:{PORT}"):
            self.refuse(403, "Requests from other web pages are refused.")
            return False
        return True

    def do_GET(self):
        if not self.checked():
            return
        path = urlparse(self.path).path
        try:
            if path in ("/", "/index.html"):
                with open(PAGE, "rb") as fh:
                    self.send(200, fh.read(), "text/html; charset=utf-8")
            elif path == "/favicon.ico":
                self.send(204, b"", "image/x-icon")
            elif path == "/api/ping":
                self.send(200, {"ok": True, "app": APP})
            elif path == "/api/state":
                self.send(200, {"ok": True, "gpu": gpu(), "busy": running(), "job": job_view(JOB)})
            elif path == "/api/results":
                self.send(200, dict(results(), ok=True))
            elif path == "/api/runs":
                self.send(200, {"ok": True, "runs": list_panel_runs(), "folder": RUNS})
            elif path == "/api/versions":
                self.send(200, {"ok": True, "versions": [dict(v, spec=versions.specs(v)) for v in versions.VERSIONS]})
            elif path == "/api/report":
                name = (parse_qs(urlparse(self.path).query).get("name") or [""])[0]
                t = read_report(name)
                if t is None:
                    return self.refuse(404, "No report with that name in panel_runs.")
                self.send(200, {"ok": True, "name": name, "text": t})
            else:
                self.refuse(404, "Not found.")
        except Exception as e:
            self.refuse(500, f"Something went wrong inside the panel: {type(e).__name__}: {e}")

    def do_POST(self):
        if not self.checked():
            return
        path = urlparse(self.path).path
        if not (self.headers.get("Content-Type") or "").startswith("application/json"):
            return self.refuse(415, "Send the request as JSON (Content-Type: application/json).")
        try:
            n = int(self.headers.get("Content-Length") or 0)
        except ValueError:
            n = -1
        if n < 0 or n > 10000:
            return self.refuse(400, "The request is too large.")
        raw = self.rfile.read(n) if n else b""
        try:
            body = json.loads(raw.decode("utf-8")) if raw else {}
        except (ValueError, UnicodeDecodeError):
            return self.refuse(400, "The request was not valid JSON.")
        if not isinstance(body, dict):
            return self.refuse(400, "The request must be a JSON object.")
        try:
            if path == "/api/check":
                res, err = check_formula(body)
            elif path == "/api/search":
                res, err = start_search(body)
            elif path == "/api/selftest":
                res, err = start_selftest(body)
            elif path == "/api/stop":
                res, err = stop_run()
            else:
                return self.refuse(404, "Unknown address.")
            if err:
                return self.refuse(409 if err == BUSY else 400, err)
            self.send(200, dict(res, ok=True))
        except Exception as e:
            self.refuse(500, f"Something went wrong inside the panel: {type(e).__name__}: {e}")

    def do_PUT(self):
        self.refuse(405, "Not allowed.")

    do_DELETE = do_PATCH = do_PUT


def _end_run():
    if running() and PROC is not None:
        JOB["stopped"] = True
        kill_tree(PROC.pid)


def serve(port=DEFAULT_PORT, open_browser=True):
    global PORT
    try:
        httpd = ThreadingHTTPServer(("127.0.0.1", port), Handler)
    except OSError:
        httpd = ThreadingHTTPServer(("127.0.0.1", 0), Handler)     # that port is taken: any free one
    PORT = httpd.server_address[1]
    httpd.daemon_threads = True
    url = f"http://127.0.0.1:{PORT}/"
    atexit.register(_end_run)
    print(f"Quadratic constants control panel: {url}")
    print(f"Searches started from the panel are saved in: {RUNS}")
    print("Keep this window open while you use the panel. Closing it (or Ctrl+C) also ends a run in progress.", flush=True)
    if open_browser:
        threading.Timer(0.6, webbrowser.open, args=(url,)).start()
    try:
        httpd.serve_forever()
    except KeyboardInterrupt:
        pass
    finally:
        _end_run()
        httpd.server_close()
    return 0


if __name__ == "__main__":
    ap = argparse.ArgumentParser(description="The control panel in the browser (127.0.0.1 only).")
    ap.add_argument("--port", type=int, default=DEFAULT_PORT)
    ap.add_argument("--no-browser", action="store_true")
    a = ap.parse_args()
    sys.exit(serve(a.port, not a.no_browser))
