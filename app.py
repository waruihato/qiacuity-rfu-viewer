#!/usr/bin/env python3
"""
QIAcuity RFU viewer.

Reads QIAcuity "RFU values" CSV exports (loose .csv files or the .zip they arrive in),
draws a 1D scatter per well like the Software Suite does, ignores the Suite's own
thresholds and calls, and lets you gate every channel by hand. On top of that:

  * A residual crosstalk correction per exposure config. The exports are already
    compensated by the Suite, so what is corrected here is what the Suite left behind.
    Which config a plate was imaged at is detected from the data, because the exports
    record no exposure or gain anywhere, and it can be overridden per imaging step.
  * Reaction mixes. A plate can hold several, each with its own target names, its own
    nesting order and its own gates -- what you need when a fluorophore changes probe
    across the plate, since the two probes need different gates even though the
    crosstalk matrix is shared.
  * Nested drop-off classes, counted off partition patterns with an occupancy
    correction rather than by subtracting channel concentrations.
  * Mixes and gates saved next to the data, not in one person's browser.
  * Import from the browser -- no command line needed.

Exposure configs, their crosstalk matrices and the assay presets are NOT built in: they
are read from the `calibration` folder beside this script, because they are specific to
one instrument and one assay. One .json per exposure config, assay presets under
`calibration/assays`; see calibration/_README.md. With no calibration the viewer still
gates, counts and computes drop-off; it just applies no correction.

Usage:
    python app.py [DATA_FOLDER] [--port 8765] [--no-browser]

Plates live in the `data` folder beside this script, and that is where Import puts them.
It starts empty; the build carries no data of its own. Pass DATA_FOLDER to read some other
folder instead. Everything is served from localhost; nothing leaves the machine.
"""
import argparse, hashlib, io, json, os, re, struct, sys, threading, time, webbrowser, zipfile
from http.server import BaseHTTPRequestHandler, ThreadingHTTPServer
from urllib.parse import unquote, urlparse, parse_qs

import numpy as np
import pandas as pd

HERE = os.path.dirname(os.path.abspath(__file__))
CHANNELS = ["G", "Y", "O", "R", "C"]
CHANNEL_LABEL = {"G": "Green", "Y": "Yellow", "O": "Orange", "R": "Red", "C": "Crimson"}
CHANNEL_COLOUR = {"G": "#1aa260", "Y": "#d9b100", "O": "#e8761b", "R": "#d23b3b", "C": "#9b30c4"}

DATA_DIR = "data"                       # beside this script; starts empty, Import fills it
LAYOUT_DIR = ".qv_layouts"              # inside the data folder, so layouts travel with plates
MAX_UPLOAD = 400 * 1024 * 1024          # one export zip is ~6-19 MB; this is slack, not a target

# ---------------------------------------------------------------------------
# Calibration: the exposure configs, their crosstalk matrices, and the assay presets.
#
# None of this is baked into the tool. It is read from the `calibration` folder beside
# this script, because it is specific to one instrument and one assay: measure it for
# yours. One .json file per exposure config in `calibration`, assay panels in
# `calibration/assays`, shared settings in `calibration/settings.json`; files whose names
# start with _ or . are skipped, so _EXAMPLE.json and _README.md document the format in
# place. With no calibration the viewer still runs - it gates, counts and computes
# drop-off - it just applies no crosstalk correction and offers no assay presets.
#
# Two things worth knowing before you measure your own, both of which cost real time to
# find out: a residual crosstalk matrix belongs to ONE exposure config and cannot be
# rescaled to another, because part of the leak is the instrument software's own
# compensation error rather than dye overlap; and it does NOT depend on plate format or
# on which probe carries a fluorophore, because a leak fraction is a ratio, so partition
# brightness cancels and only the dye's emission spectrum matters.
#
# Target names are likewise not built in. The exports carry no target, assay or probe
# column - only the channel letter - so the tool cannot know what is on a plate, and a
# plate arriving pre-labelled would be showing a guess dressed as a reading. An unnamed
# channel reads Green/Yellow/Orange/Red/Crimson until somebody says otherwise.
# ---------------------------------------------------------------------------
# Where calibration lives, all of it beside this script:
#
#   calibration/
#     HA_adapted.json      one exposure config and its matrix -- the file name is the id
#     HA_old.json          another
#     settings.json        shared detection settings (optional)
#     assays/
#       HBV_5plex_PreS2.json   one assay panel: target names and nesting
#     _README.md           how to write one       } committed to the repo;
#     _EXAMPLE.json        a documented template  } a leading _ means "not loaded"
#
# One file per preset, named for the preset. Anything starting with "_" is skipped, so
# templates and notes can sit in the folder without being mistaken for a config.
CALIBRATION_DIR = "calibration"
CALIBRATION_SETTINGS = "settings.json"
ASSAY_SUBDIR = "assays"
LEGACY_CALIBRATION_FILE = "calibration.json"   # the single-file layout this replaced
TARGET_NAME = {}                       # no default target names; see above

# Channel the detection score is measured against: score = median over the other four of
# baseline(ch) / baseline(reference). Pick the channel your configs treat most differently
# from the rest -- a channel deliberately held at a low exposure makes the ratios large and
# the configs easy to tell apart. Overridable as "detect_reference" in settings.json.
DETECT_REFERENCE = "Y"


def _bad(where, msg):
    raise ValueError("%s: %s" % (os.path.basename(where), msg))


def _check_config(c, where):
    """Validate one exposure-config preset in place, filling in what it may omit.

    Validated rather than trusted: a malformed matrix would silently corrupt every
    corrected value on every plate, which is far worse than refusing to start.
    """
    cid = c.get("id") or os.path.splitext(os.path.basename(where))[0]
    c["id"] = cid
    K = c.get("K")
    if (not isinstance(K, list) or len(K) != 5
            or any(not isinstance(r, list) or len(r) != 5 for r in K)):
        _bad(where, "needs a 5x5 K matrix")
    for i, row in enumerate(K):
        for j, v in enumerate(row):
            if not isinstance(v, (int, float)) or isinstance(v, bool):
                _bad(where, "non-numeric K[%d][%d]" % (i, j))
        if abs(K[i][i]) > 1e-12:
            _bad(where, "non-zero K[%d][%d]; the diagonal is not leak" % (i, i))
    det = c.get("detect") or {}
    lo, hi = det.get("score_min"), det.get("score_max")
    for name, v in (("score_min", lo), ("score_max", hi)):
        if v is not None and not isinstance(v, (int, float)):
            _bad(where, "detect.%s must be a number or null" % name)
    if lo is not None and hi is not None and lo > hi:
        _bad(where, "detect.score_min (%s) is above detect.score_max (%s)" % (lo, hi))
    c["detect"] = {"score_min": lo, "score_max": hi}
    c.setdefault("label", cid)
    return c


def _json_files(folder):
    """Preset files in a folder, sorted. A leading _ means "not a preset": that is how a
    template or a note can live beside the real ones without being loaded as one."""
    if not os.path.isdir(folder):
        return []
    return [os.path.join(folder, n) for n in sorted(os.listdir(folder))
            if n.lower().endswith(".json")
            and not n.startswith(("_", "."))
            and n != CALIBRATION_SETTINGS]


def load_calibration(folder=None):
    """Read the calibration folder.

    Returns (exposure_configs, assay_presets, detect_reference). One file per preset,
    the file name being the preset id unless the file sets one. Falls back to the old
    single calibration.json if the folder is absent, so an older setup still runs.
    """
    folder = folder or os.path.join(HERE, CALIBRATION_DIR)
    if not os.path.isdir(folder):
        legacy = os.path.join(HERE, LEGACY_CALIBRATION_FILE)
        if os.path.exists(legacy):
            return _load_legacy(legacy)
        return [], [], DETECT_REFERENCE

    ref = DETECT_REFERENCE
    spath = os.path.join(folder, CALIBRATION_SETTINGS)
    if os.path.exists(spath):
        with open(spath, encoding="utf-8") as f:
            st = json.load(f)
        chans = st.get("channels", CHANNELS)
        if list(chans) != CHANNELS:
            _bad(spath, "channels must be %r, got %r" % (CHANNELS, chans))
        ref = st.get("detect_reference", ref)
        if ref not in CHANNELS:
            _bad(spath, "detect_reference must be one of %r, got %r" % (CHANNELS, ref))

    configs, seen = [], {}
    for path in _json_files(folder):
        with open(path, encoding="utf-8") as f:
            c = json.load(f)
        if not isinstance(c, dict):
            _bad(path, "should hold one exposure config object")
        c = _check_config(c, path)
        c["source"] = os.path.basename(path)
        if c["id"] in seen:
            _bad(path, "id %r is already used by %s" % (c["id"], seen[c["id"]]))
        seen[c["id"]] = c["source"]
        configs.append(c)

    # Overlapping ranges would make detection depend on file order, which is not
    # something anybody should have to reason about. Say so instead.
    for i, a in enumerate(configs):
        for b in configs[i + 1:]:
            alo = a["detect"]["score_min"]
            ahi = a["detect"]["score_max"]
            blo = b["detect"]["score_min"]
            bhi = b["detect"]["score_max"]
            if (alo is None or bhi is None or alo <= bhi) and \
               (blo is None or ahi is None or blo <= ahi):
                _bad(a["source"], "detection range overlaps %s (%r vs %r); a plate would "
                                  "match both and which one won would depend on the file "
                                  "names" % (b["source"], a["detect"], b["detect"]))

    presets = []
    for path in _json_files(os.path.join(folder, ASSAY_SUBDIR)):
        with open(path, encoding="utf-8") as f:
            pr = json.load(f)
        if not isinstance(pr, dict):
            _bad(path, "should hold one assay preset object")
        pr.setdefault("name", os.path.splitext(os.path.basename(path))[0])
        pr.setdefault("targets", {})
        pr.setdefault("roles", {})
        pr["source"] = os.path.join(ASSAY_SUBDIR, os.path.basename(path))
        presets.append(pr)

    return configs, presets, ref


def _load_legacy(path):
    """The previous single-file calibration.json: everything in one document."""
    with open(path, encoding="utf-8") as f:
        cal = json.load(f)
    chans = cal.get("channels", CHANNELS)
    if list(chans) != CHANNELS:
        _bad(path, "channels must be %r, got %r" % (CHANNELS, chans))
    ref = cal.get("detect_reference", DETECT_REFERENCE)
    if ref not in CHANNELS:
        _bad(path, "detect_reference must be one of %r, got %r" % (CHANNELS, ref))
    configs = []
    for c in (cal.get("exposure_configs") or []):
        if not c.get("id"):
            _bad(path, "an exposure config has no id")
        configs.append(_check_config(c, path))
    presets = cal.get("assay_presets") or []
    for pr in presets:
        pr.setdefault("name", "unnamed preset")
        pr.setdefault("targets", {})
        pr.setdefault("roles", {})
    return configs, presets, ref



EXPOSURE_CONFIGS, ASSAY_PRESETS = [], []
CONFIG_BY_ID = {}


def set_calibration(configs, presets, reference=None):
    global EXPOSURE_CONFIGS, ASSAY_PRESETS, CONFIG_BY_ID, DETECT_REFERENCE
    EXPOSURE_CONFIGS, ASSAY_PRESETS = configs, presets
    CONFIG_BY_ID = {c["id"]: c for c in configs}
    if reference:
        DETECT_REFERENCE = reference



FNAME_RE = re.compile(
    r"^(?P<plate>.+?)_RFU_img(?P<img>\d+)_(?P<ch>G|Y|O|R|C|REF)_(?P<stamp>\d{2}_\d{2}_\d{4}_\d{2}_\d{2}_\d{2})",
    re.IGNORECASE)
ZIP_RE = re.compile(
    r"^(?P<plate>.+?)_RFU_img(?P<img>\d+)_(?P<chs>[GYORC_]+)_(?P<stamp>\d{2}_\d{2}_\d{4}_\d{2}_\d{2}_\d{2})",
    re.IGNORECASE)


def _stamp_key(s):
    # dd_mm_yyyy_HH_MM_SS -> sortable tuple
    p = s.split("_")
    return (p[2], p[1], p[0], p[3], p[4], p[5])


def discover(folder):
    """Find every (plate, imaging step) in the folder.

    One export writes its channels seconds apart, so channels are grouped by the
    container they came from (a zip, or the loose files in the folder) and the
    newest complete container wins for each imaging step.
    """
    cand = {}

    def offer(plate, img, ch, stamp, container, kind, path, member=None):
        key = (plate, int(img))
        by_ch = cand.setdefault(key, {}).setdefault(container, {})
        prev = by_ch.get(ch.upper())
        if prev is None or _stamp_key(stamp) > _stamp_key(prev[0]):
            by_ch[ch.upper()] = (stamp, kind, path, member)

    files = []
    for root, dirs, names in os.walk(folder):
        dirs[:] = sorted(d for d in dirs if not d.startswith(".") and d != "__pycache__")
        files.extend(os.path.join(root, n) for n in sorted(names))

    for path in files:
        name = os.path.basename(path)
        if not os.path.isfile(path):
            continue
        stem = os.path.splitext(name)[0]
        if name.lower().endswith(".csv"):
            m = FNAME_RE.match(stem)
            if m:
                offer(m["plate"], m["img"], m["ch"], m["stamp"], ("loose", os.path.dirname(path)), "csv", path)
        elif name.lower().endswith(".zip"):
            m = ZIP_RE.match(stem)
            if not m:
                continue
            try:
                with zipfile.ZipFile(path) as z:
                    members = z.namelist()
            except Exception:
                continue
            for mem in members:
                mm = FNAME_RE.match(os.path.splitext(os.path.basename(mem))[0])
                if mm:
                    offer(mm["plate"], mm["img"], mm["ch"], mm["stamp"],
                          ("zip", path), "zip", path, mem)

    out = []
    for (plate, img), containers in sorted(cand.items(), key=lambda kv: (kv[0][0], kv[0][1])):
        complete = [(max(_stamp_key(v[0]) for v in chs.values()), cont, chs)
                    for cont, chs in containers.items()
                    if all(c in chs for c in CHANNELS)]
        if not complete:
            continue
        stamp_key, cont, chs = max(complete, key=lambda t: t[0])
        out.append({
            "plate": plate, "img": img,
            "stamp": max((v[0] for v in chs.values()), key=_stamp_key),
            "origin": os.path.basename(cont[1]) if cont[0] == "zip" else "loose CSV files",
            "sources": {c: (chs[c][1], chs[c][2], chs[c][3]) for c in CHANNELS},
            "id": "%s::img%d" % (plate, img),
        })
    return out


def _read_one(kind, path, member):
    if kind == "zip":
        with zipfile.ZipFile(path) as z:
            raw = z.read(member)
        buf = io.BytesIO(raw)
    else:
        buf = path
    cols = ["Well", "Sample", "Partition", "Is invalid", "RFU", "Cycled volume"]
    return pd.read_csv(buf, skiprows=1, encoding="utf-8-sig", low_memory=False,
                       usecols=cols, dtype={"Is invalid": str, "Sample": str})


def _two_means(x, iters=40):
    """Split a 1-D sample into low/high cluster; return (low_mean, high_mean)."""
    x = x[np.isfinite(x)]
    if x.size < 50:
        return (float(np.median(x)) if x.size else 0.0, float(np.median(x)) if x.size else 0.0)
    t = (np.percentile(x, 5) + np.percentile(x, 95)) / 2.0
    lo = hi = t
    for _ in range(iters):
        a, b = x[x <= t], x[x > t]
        if a.size < 5 or b.size < 5:
            break
        lo, hi = a.mean(), b.mean()
        nt = (lo + hi) / 2.0
        if abs(nt - t) < 1e-6:
            t = nt
            break
        t = nt
    return float(lo), float(hi)


def _cache_name(image_id, sig, cache_dir):
    """A cache file name that fits in a Windows path.

    The signature is five channel filenames with sizes and mtimes, which runs to
    something like 900 characters. Spelling it out and truncating cost a real user a
    crash: their plate name was long and they had unzipped the tool into
    Downloads\\<folder> (1)\\<folder>, so cache_dir alone was 101 characters, and
    101 + 180 + 4 came to 285. Windows caps a path at 260 unless LongPathsEnabled is
    set in the registry, which it is NOT by default, and an over-long path fails as
    FileNotFoundError -- it reads as a missing file, not as a path that is too long.

    So the signature is hashed, and the readable prefix is trimmed to whatever room is
    left under a 240-character budget. In a deep enough folder the prefix disappears
    entirely and the name is just the hash; the cache still works, it is only harder
    to read by eye.
    """
    digest = hashlib.sha1("|".join(sig).encode("utf-8")).hexdigest()[:16]
    room = 240 - len(os.path.abspath(cache_dir)) - 1 - len(digest) - 1 - len(".npz")
    stem = re.sub(r"[^A-Za-z0-9]+", "_", image_id)[:max(0, min(72, room))].strip("_")
    return (stem + "_" + digest if stem else digest) + ".npz"


def build(entry, cache_dir):
    """Parse one imaging step into arrays; cache the result."""
    os.makedirs(cache_dir, exist_ok=True)
    sig = []
    for ch in CHANNELS:
        kind, path, member = entry["sources"][ch]
        st = os.stat(path)
        sig.append("%s|%s|%d|%d" % (ch, member or os.path.basename(path), st.st_size, int(st.st_mtime)))
    sig.append("v3")   # bump when the parse changes, so old caches are not reused
    cache = os.path.join(cache_dir, _cache_name(entry["id"], sig, cache_dir))
    if os.path.exists(cache):
        z = np.load(cache, allow_pickle=True)
        return {k: z[k] for k in z.files}

    base = None
    rfu = {}
    invalid = None
    blank = {}
    for ch in CHANNELS:
        kind, path, member = entry["sources"][ch]
        df = _read_one(kind, path, member)
        bad = (df["Is invalid"].fillna("0").values != "0")
        v = df["RFU"].to_numpy(dtype=np.float32)
        # A blank RFU is unusable whatever the Suite called the partition, and it
        # does happen on a partition the Suite itself called valid. Left
        # in, it poisons the baseline, the crosstalk correction and every corrected
        # value, so drop it here and keep all five channels on one partition set.
        miss = ~np.isfinite(v)
        blank[ch] = int((miss & ~bad).sum())
        bad = bad | miss
        if base is None:
            base = df[["Well", "Sample", "Partition", "Cycled volume"]].copy()
            invalid = bad
        else:
            invalid = invalid | bad
        rfu[ch] = v

    valid = ~invalid
    wells, well_idx = np.unique(base["Well"].to_numpy(), return_inverse=True)

    def wkey(w):
        return (int(w[1:]), w[0])
    order = sorted(range(len(wells)), key=lambda i: wkey(str(wells[i])))
    remap = np.empty(len(wells), dtype=np.int64)
    for new, old in enumerate(order):
        remap[old] = new
    well_idx = remap[well_idx]
    wells = np.array([str(wells[i]) for i in order])

    samples, cyc, npart = [], [], []
    for w in range(len(wells)):
        m = well_idx == w
        samples.append(str(base["Sample"].to_numpy()[m][0]))
        cyc.append(float(base["Cycled volume"].to_numpy()[m][0]))
        npart.append(int(m.sum()))

    baseline = np.zeros((len(wells), len(CHANNELS)), dtype=np.float32)
    for ci, ch in enumerate(CHANNELS):
        v = rfu[ch]
        for w in range(len(wells)):
            m = (well_idx == w) & valid
            lo, hi = _two_means(v[m])
            baseline[w, ci] = lo

    keep = np.flatnonzero(valid)
    out = {
        "wells": wells,
        "samples": np.array(samples),
        "cycled": np.array(cyc, dtype=np.float32),
        "npart": np.array(npart, dtype=np.int32),
        "well_idx": well_idx[keep].astype(np.int32),
        "baseline": baseline,
        "n_total": np.array([len(valid)]),
        "n_valid": np.array([int(valid.sum())]),
        "n_blank": np.array([blank[c] for c in CHANNELS], dtype=np.int64),
    }
    for ch in CHANNELS:
        out["rfu_" + ch] = rfu[ch][keep]
    np.savez_compressed(cache, **out)
    return out


def detect_config(data):
    """Work out which exposure config an export was imaged at, from its baselines.

    The exports record no exposure or gain anywhere, so this reads it off the background
    instead. Background fluorescence scales with exposure time, so when two configs use
    different relative exposures across the channels, the ratio of one channel's baseline
    to another's separates them. The score here is the median of
    baseline(ch) / baseline(reference) over the non-reference channels. Being a ratio it
    does not care about plate format or partition volume, so one set of cuts covers both.

    Each exposure config gives the score range it occupies, as
    `detect: {score_min, score_max}` (either may be null for open-ended). A score in no
    config's range comes back as None and nothing is corrected -- which is the point. A
    plate corrected with the wrong matrix looks entirely plausible, so guessing is worse
    than declining, and a config somebody has not characterised should not be guessed into
    one they have.
    """
    med = np.median(np.asarray(data["baseline"], dtype=float), axis=0)
    by = {c: float(med[i]) for i, c in enumerate(CHANNELS)}
    ref = max(by[DETECT_REFERENCE], 0.5)
    ratios = {c: by[c] / ref for c in CHANNELS if c != DETECT_REFERENCE}
    score = float(np.median(list(ratios.values())))

    cid = None
    for c in EXPOSURE_CONFIGS:
        lo = c.get("detect", {}).get("score_min")
        hi = c.get("detect", {}).get("score_max")
        if (lo is None or score >= lo) and (hi is None or score <= hi):
            cid = c["id"]
            break
    return {
        "config": cid,
        "score": round(score, 3),
        "reference": DETECT_REFERENCE,
        "baseline": {c: round(by[c], 2) for c in CHANNELS},
        "ratios": {c: round(v, 2) for c, v in ratios.items()},
        "ranges": [{"id": c["id"], "label": c.get("label", c["id"]),
                    "score_min": c.get("detect", {}).get("score_min"),
                    "score_max": c.get("detect", {}).get("score_max")}
                   for c in EXPOSURE_CONFIGS],
    }


def fit_matrix(data, min_neg=500, min_pos=50, min_rise=4.0):
    """Estimate a residual crosstalk matrix K[target][source] from the data.

    A starting point for characterising a NEW exposure config, not something to run per
    plate: put the result in the calibration folder once and leave it.

    Two traps, both of which cost real time to discover. First, this needs partitions
    positive for exactly one channel, so it returns nonsense wherever targets co-occur by
    construction -- nested transcripts read on one mix, or a plate of plasmids carrying
    several targets each. Coefficients above 1 are the tell. Second, gates live in
    corrected space while the matrix is fitted from gated data, so the two are mutually
    dependent: fit, re-gate, refit until it settles, which takes a handful of rounds.

    The reliable way is a single-plex calibration plate instead: one well per dye holding
    only that assay's primers and probe, plus a no-template control. Every coefficient is
    then measured with nothing confounded.
    """
    nch = len(CHANNELS)
    rfu = np.stack([data["rfu_" + c] for c in CHANNELS], axis=1)
    widx = data["well_idx"]
    nwell = len(data["wells"])
    baseline = data["baseline"]

    pos = np.zeros(rfu.shape, dtype=bool)
    for w in range(nwell):
        m = widx == w
        if not m.any():
            continue
        for ci in range(nch):
            lo, hi = _two_means(rfu[m, ci])
            pos[m, ci] = rfu[m, ci] > (lo + hi) / 2.0

    samples = [[[] for _ in range(nch)] for _ in range(nch)]
    counts = np.zeros((nch, nch), dtype=int)
    for w in range(nwell):
        m = widx == w
        if not m.any():
            continue
        dev = rfu[m] - baseline[w]
        subpos = pos[m]
        for t in range(nch):
            neg = ~subpos[:, t]
            if neg.sum() < min_neg:
                continue
            srcs = [s for s in range(nch)
                    if s != t
                    and int((subpos[:, s] & neg).sum()) >= min_pos
                    and float(np.median(dev[subpos[:, s] & neg, s])) >= min_rise]
            if not srcs:
                continue
            X = np.column_stack([dev[neg][:, s] for s in srcs] + [np.ones(int(neg.sum()))])
            y = dev[neg][:, t]
            try:
                coef, *_ = np.linalg.lstsq(X, y, rcond=None)
            except np.linalg.LinAlgError:
                continue
            for i, s in enumerate(srcs):
                if not np.isfinite(coef[i]):
                    continue
                samples[t][s].append(float(coef[i]))
                counts[t][s] += 1

    K = [[0.0] * nch for _ in range(nch)]
    for t in range(nch):
        for s in range(nch):
            if t != s and samples[t][s]:
                v = float(np.median(samples[t][s]))
                K[t][s] = round(v, 4) if np.isfinite(v) else 0.0
    return {"K": K, "wells_used": counts.tolist(), "channels": CHANNELS}


def _safe_name(s):
    return re.sub(r"[^A-Za-z0-9._ +-]+", "_", s).strip() or "unnamed"


class App:
    def __init__(self, folder):
        self.folder = folder
        self.cache_dir = os.path.join(HERE, ".cache")
        self.layout_dir = os.path.join(folder, LAYOUT_DIR)
        self.import_dir = folder          # imports land in the data folder itself
        self.entries = discover(folder)
        self.loaded = {}
        self.lock = threading.Lock()

    def rescan(self):
        with self.lock:
            self.entries = discover(self.folder)
        return len(self.entries)

    def meta(self):
        return {
            "folder": self.folder,
            "channels": CHANNELS,
            "labels": CHANNEL_LABEL,
            "colours": CHANNEL_COLOUR,
            "targets": TARGET_NAME,
            "presets": ASSAY_PRESETS,
            "has_calibration": bool(EXPOSURE_CONFIGS),
            "calibration_dir": os.path.join(HERE, CALIBRATION_DIR),
            "import_dir": self.import_dir,
            "layout_dir": self.layout_dir,
            "configs": [{k: v for k, v in c.items()} for c in EXPOSURE_CONFIGS],
            "images": [{"id": e["id"], "plate": e["plate"], "img": e["img"],
                        "stamp": e["stamp"], "origin": e["origin"]}
                       for e in self.entries],
        }

    def get(self, image_id):
        with self.lock:
            if image_id in self.loaded:
                return self.loaded[image_id]
            entry = next((e for e in self.entries if e["id"] == image_id), None)
        if entry is None:
            raise KeyError(image_id)
        data = build(entry, self.cache_dir)
        with self.lock:
            self.loaded[image_id] = data
        return data

    # ---- plate layouts (reaction mixes, target names, gates) ----------------
    # Saved next to the data rather than in localStorage, so a gate someone set
    # survives a cleared browser and is visible to whoever opens the plate next.
    def layout_path(self, plate):
        return os.path.join(self.layout_dir, _safe_name(plate) + ".json")

    def get_layout(self, plate):
        try:
            with open(self.layout_path(plate), encoding="utf-8") as f:
                return json.load(f)
        except FileNotFoundError:
            return {}
        except Exception as exc:
            return {"error": "could not read layout: %s" % exc}

    def put_layout(self, plate, obj):
        os.makedirs(self.layout_dir, exist_ok=True)
        path = self.layout_path(plate)
        tmp = path + ".tmp"
        obj = dict(obj)
        obj["plate"] = plate
        obj["saved"] = time.strftime("%Y-%m-%d %H:%M:%S")
        with open(tmp, "w", encoding="utf-8") as f:
            json.dump(obj, f, indent=1)
        os.replace(tmp, path)
        return {"ok": True, "path": path, "saved": obj["saved"]}

    # ---- import ------------------------------------------------------------
    def save_upload(self, filename, blob):
        name = os.path.basename(filename.replace("\\", "/"))
        ext = os.path.splitext(name)[1].lower()
        if ext not in (".csv", ".zip"):
            raise ValueError("only .csv and .zip exports can be imported, not %r" % (ext or name))

        # Check it actually holds RFU data before writing it anywhere. The Suite also
        # produces a whole-plate export ("exported-plate-<name>-<uuid>.zip", which runs to
        # hundreds of MB) and that is not this: it would copy, yield nothing, and leave
        # someone wondering why Import did nothing.
        stem = os.path.splitext(name)[0]
        if ext == ".zip":
            try:
                with zipfile.ZipFile(io.BytesIO(blob)) as z:
                    members = z.namelist()
            except Exception:
                raise ValueError("%s is not a readable .zip" % name)
            hits = [m for m in members
                    if FNAME_RE.match(os.path.splitext(os.path.basename(m))[0])]
            if not hits:
                raise ValueError(
                    "%s holds no RFU channel files. Expected names like "
                    "'<plate>_RFU_img1_G_<date>.csv' inside. If this is the whole-plate "
                    "export, that is a different thing -- use the Suite's RFU values export"
                    % name)
        elif not FNAME_RE.match(stem):
            raise ValueError(
                "%s is not an RFU channel export. Expected a name like "
                "'<plate>_RFU_img1_G_03_12_2026_22_52_12_UTC+11_00.csv'" % name)

        name = _safe_name(name)
        os.makedirs(self.import_dir, exist_ok=True)
        path = os.path.join(self.import_dir, name)
        stem, ext2 = os.path.splitext(path)
        n = 2
        while os.path.exists(path):
            path = "%s (%d)%s" % (stem, n, ext2)
            n += 1
        with open(path, "wb") as f:
            f.write(blob)
        return path


def _jdump(obj):
    """JSON the browser can actually parse: NaN and Infinity are not valid JSON."""
    def clean(o):
        if isinstance(o, float):
            return o if o == o and abs(o) != float("inf") else None
        if isinstance(o, dict):
            return {k: clean(v) for k, v in o.items()}
        if isinstance(o, (list, tuple)):
            return [clean(v) for v in o]
        return o
    return json.dumps(clean(obj), allow_nan=False).encode("utf-8")


def pack(data, detect):
    """Binary payload: 4-byte header length, JSON header, then float32 blocks."""
    header = {
        "wells": [str(w) for w in data["wells"]],
        "samples": [str(s) for s in data["samples"]],
        "cycled": [float(x) for x in data["cycled"]],
        "npart": [int(x) for x in data["npart"]],
        "baseline": data["baseline"].astype(float).tolist(),
        "n": int(data["well_idx"].size),
        "n_total": int(data["n_total"][0]),
        "n_valid": int(data["n_valid"][0]),
        "n_blank": [int(x) for x in data.get("n_blank", [0] * len(CHANNELS))],
        "channels": CHANNELS,
        "detect": detect,
    }
    hb = _jdump(header)
    parts = [struct.pack("<I", len(hb)), hb, data["well_idx"].astype("<i4").tobytes()]
    for ch in CHANNELS:
        parts.append(data["rfu_" + ch].astype("<f4").tobytes())
    return b"".join(parts)


class Handler(BaseHTTPRequestHandler):
    app = None
    protocol_version = "HTTP/1.1"

    def log_message(self, *a):
        pass

    def _send(self, code, body, ctype):
        self.send_response(code)
        self.send_header("Content-Type", ctype)
        self.send_header("Content-Length", str(len(body)))
        self.send_header("Cache-Control", "no-store")
        self.end_headers()
        self.wfile.write(body)

    def _body(self):
        n = int(self.headers.get("Content-Length") or 0)
        if n > MAX_UPLOAD:
            raise ValueError("upload too large (%d bytes)" % n)
        return self.rfile.read(n) if n else b""

    def do_GET(self):
        path = urlparse(self.path).path
        try:
            if path in ("/", "/index.html"):
                with open(os.path.join(HERE, "index.html"), "rb") as f:
                    return self._send(200, f.read(), "text/html; charset=utf-8")
            if path == "/api/meta":
                return self._send(200, _jdump(self.app.meta()), "application/json")
            if path.startswith("/api/layout/"):
                plate = unquote(path.split("/api/layout/", 1)[1])
                return self._send(200, _jdump(self.app.get_layout(plate)), "application/json")
            if path.startswith("/api/fit/"):
                image_id = unquote(path.split("/api/fit/", 1)[1])
                return self._send(200, _jdump(fit_matrix(self.app.get(image_id))), "application/json")
            if path.startswith("/api/data/"):
                image_id = unquote(path.split("/api/data/", 1)[1])
                data = self.app.get(image_id)
                return self._send(200, pack(data, detect_config(data)), "application/octet-stream")
            self._send(404, b"not found", "text/plain")
        except Exception as exc:  # noqa: BLE001
            import traceback
            traceback.print_exc()
            self._send(500, _jdump({"error": str(exc)}), "application/json")

    def do_PUT(self):
        path = urlparse(self.path).path
        try:
            if path.startswith("/api/layout/"):
                plate = unquote(path.split("/api/layout/", 1)[1])
                obj = json.loads(self._body().decode("utf-8") or "{}")
                return self._send(200, _jdump(self.app.put_layout(plate, obj)), "application/json")
            self._send(404, b"not found", "text/plain")
        except Exception as exc:  # noqa: BLE001
            import traceback
            traceback.print_exc()
            self._send(500, _jdump({"error": str(exc)}), "application/json")

    def do_POST(self):
        parsed = urlparse(self.path)
        path, q = parsed.path, parse_qs(parsed.query)
        try:
            if path == "/api/import":
                name = (q.get("name") or ["upload.zip"])[0]
                blob = self._body()
                if not blob:
                    raise ValueError("empty upload")
                saved = self.app.save_upload(name, blob)
                found = self.app.rescan()
                return self._send(200, _jdump({
                    "ok": True, "saved": os.path.basename(saved),
                    "folder": self.app.import_dir, "images": found,
                    "meta": self.app.meta()}), "application/json")
            if path == "/api/rescan":
                self.app.rescan()
                return self._send(200, _jdump({"ok": True, "meta": self.app.meta()}), "application/json")
            self._send(404, b"not found", "text/plain")
        except Exception as exc:  # noqa: BLE001
            import traceback
            traceback.print_exc()
            self._send(500, _jdump({"error": str(exc)}), "application/json")


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("folder", nargs="?", default=None,
                    help="folder holding the RFU exports (default: the 'data' folder "
                         "beside this script)")
    ap.add_argument("--port", type=int, default=8765)
    ap.add_argument("--no-browser", action="store_true")
    args = ap.parse_args()

    # Keep the console messages visible even when stdout is piped or redirected -- the
    # "folder is empty, here is what to import" message is the one a new user needs most.
    try:
        sys.stdout.reconfigure(line_buffering=True)
    except Exception:
        pass

    # The data folder lives beside this script and is created empty on first run. No
    # searching upward: the build should carry no data of its own and should not pick up
    # whatever happens to sit in a parent folder.
    folder = os.path.abspath(args.folder or os.path.join(HERE, DATA_DIR))
    os.makedirs(folder, exist_ok=True)

    try:
        set_calibration(*load_calibration())
    except Exception as exc:  # noqa: BLE001
        print("Could not read the %s folder:\n  %s" % (CALIBRATION_DIR, exc))
        print("\nFix it or move it aside. Refusing to start rather than run uncorrected")
        print("while looking as though it were corrected.")
        return 2
    if EXPOSURE_CONFIGS:
        print("Calibration from %s%s:" % (CALIBRATION_DIR, os.sep))
        for c in EXPOSURE_CONFIGS:
            det = c["detect"]
            lo, hi = det.get("score_min"), det.get("score_max")
            if lo is not None and hi is not None:
                rng = "score %s to %s" % (lo, hi)
            elif lo is not None:
                rng = "score >= %s" % lo
            elif hi is not None:
                rng = "score <= %s" % hi
            else:
                rng = "never auto-detected"
            print("  %-28s %-24s %s" % (c.get("source", c["id"]), c["id"], rng))
        for p in ASSAY_PRESETS:
            print("  %-28s %s" % (p.get("source", ASSAY_SUBDIR), p["name"]))
    else:
        print("No calibration presets in %s%s -- running without crosstalk correction."
              % (CALIBRATION_DIR, os.sep))
        print("Copy %s to a new file there and fill it in to enable it."
              % os.path.join(CALIBRATION_DIR, "_EXAMPLE.json"))

    app = App(folder)
    print("Data folder: %s" % folder)
    if app.entries:
        for e in app.entries:
            print("  %-58s img%-3d exported %s" % (e["plate"][:58], e["img"], e["stamp"]))
    else:
        print("")
        print("  Empty so far. Use 'Import plate' in the browser, or drag the export onto")
        print("  the window, or just copy the .zip straight into that folder and press")
        print("  'Rescan folder'. The file you want from the Software Suite is the")
        print("  RFU values export, named like:")
        print("    <plate>_RFU_img1_G_Y_O_R_C_<date>_UTC+11_00.zip")

    Handler.app = app
    srv = ThreadingHTTPServer(("127.0.0.1", args.port), Handler)
    url = "http://127.0.0.1:%d/" % args.port
    print("\nServing %s   (Ctrl-C to stop)" % url)
    if not args.no_browser:
        threading.Timer(0.5, lambda: webbrowser.open(url)).start()
    try:
        srv.serve_forever()
    except KeyboardInterrupt:
        print("\nstopped")
    return 0


if __name__ == "__main__":
    sys.exit(main())
