#!/usr/bin/env python
# modified using Claude Code with claude-opus-4-8 by H. Schellman on 2026-12-18 at 20:42 UTC
# modified using Claude Code with claude-opus-4-8 by H. Schellman on 2026-12-18 at 22:57 UTC
# modified using Claude Code with claude-opus-4-8 by H. Schellman on 2026-12-19 at 01:16 UTC
"""
Event input: ONE place that reads an event off disk and hands back its arrays in
usable form, so the rest of the code (draw_wires.py, truth.py) only consumes --
it never opens a file itself.

The `Event` container understands every input the dumps produce:

    .npy / .npy.gz   a bare wire array (channels x ticks); truth/reco, if any,
                     live in a parallel _truth_N.h5 (legacy layout)
    .h5  / .h5.gz    the newer combined file: the wire array as dataset
                     `wires/wires`, plus groups `info` (run/event), `generator`
                     (MC truth), `largeant` (Geant4) and `reco` (tracks/showers)

A .gz is decompressed to a temp file (h5py / np.load can't read a gzip stream in
place); temp files and open handles are released by close() or at interpreter
exit. Open one with `Event(path)` (optionally `truth_path=` to point at a legacy
parallel truth h5), then ask it for what you need:

    ev = Event(args.file)
    ev.wires            # 2D (channel, tick) array-like (lazy h5 dataset / mmap)
    ev.run_event        # {'run','subrun','event'[, 'time']} or None
    ev.generator()      # raw generator arrays (dict) or None   -> truth.py
    ev.largeant()       # raw Geant4 arrays (dict) or None       -> truth.py
    ev.tracks()         # list of (M,3) reco track point arrays  -> draw_wires

Reading is separated from using on purpose: this module shapes the arrays (units
left as stored, columns documented), while truth.py interprets the MC and
draw_wires.py draws. No ROOT / geometry / matplotlib dependency -- h5py + numpy.
"""

import atexit
import gzip
import os
import re
import shutil
import tempfile

import numpy as np

# temp files + open h5 handles to release at exit (also freed by Event.close)
_OPEN = []


def _cleanup():
    for handle, tmp in _OPEN:
        if handle is not None:
            try:
                handle.close()
            except Exception:
                pass
        if tmp:
            try:
                os.unlink(tmp)
            except OSError:
                pass
    del _OPEN[:]


atexit.register(_cleanup)


def _gunzip_to_temp(path, suffix):
    """Decompress a .gz to a fresh temp file (given suffix); return its path.
    Streamed in 4 MiB chunks so a big (mostly-zero) array isn't held twice."""
    fd, tmp = tempfile.mkstemp(suffix=suffix)
    os.close(fd)
    with gzip.open(path, "rb") as src, open(tmp, "wb") as dst:
        shutil.copyfileobj(src, dst, length=1 << 22)
    return tmp


def _nan_break_on_jumps(seg, max_step_cm):
    """Return the SAME track with a row of NaNs inserted at every too-large step,
    so it stays ONE track (one entry, one polyline) but isn't drawn across the
    gap -- matplotlib lifts the pen at a NaN. This keeps the track COUNT honest
    (one reco track in, one out) while hiding the jump lines.

    A track's trajectory points are closely spaced; a big step between adjacent
    points (e.g. a pandora point stored 20-150 cm off its neighbours, a reco
    artefact) is cut. The test is the squared step length
    (x-x')^2+(y-y')^2+(z-z')^2 vs max_step_cm^2 (no sqrt). max_step_cm None or
    <=0 disables it -> the track is returned unchanged."""
    seg = np.asarray(seg, dtype=float)
    if len(seg) < 2 or max_step_cm is None or max_step_cm <= 0:
        return seg
    d2 = np.sum(np.diff(seg, axis=0) ** 2, axis=1)       # squared step lengths
    cuts = np.nonzero(d2 > float(max_step_cm) ** 2)[0]   # break AFTER row k
    if cuts.size == 0:
        return seg
    nan_row = np.full((1, seg.shape[1]), np.nan)
    pieces, start = [], 0
    for k in cuts:
        pieces.append(seg[start:k + 1])
        pieces.append(nan_row)          # pen-up between the two sides of the jump
        start = k + 1
    pieces.append(seg[start:])
    return np.vstack(pieces)


def run_event_from_name(path):
    """Best-effort (run, subrun, event) parsed off a dump file name -- the
    fallback when there is no info/info or generator/info dataset.

      event   : trailing _event_N / _truth_N / eventN index.
      run/sub : the two integers after the detector-grid token in the official
                production names (..._1x2x6_<run>_<subrun>_...); the simple
                single-particle names have none -> left None.
    Returns {'run','subrun','event'} (None for a missing field), or None."""
    base = os.path.basename(str(path))
    ev = None
    m = re.search(r"(?:event|truth)_?(\d+)", base)
    if m:
        ev = int(m.group(1))
    run = subrun = None
    m = re.search(r"\d+x\d+x\d+_(\d+)_(\d+)", base)
    if m:
        run, subrun = int(m.group(1)), int(m.group(2))
    if ev is None and run is None:
        return None
    return {"run": run, "subrun": subrun, "event": ev}


def parallel_truth_path(event_path):
    """Legacy layout: eventX.npy -> its parallel truthX.h5 in the same dir, or
    None if absent. (Combined .h5 events carry their own truth, so this is only
    used for a bare .npy.)"""
    d, base = os.path.split(str(event_path))
    m = re.search(r"event_?(\d+)\.npy", base)
    if not m:
        return None
    for cand in ("truth_{}.h5".format(m.group(1)),
                 "truth{}.h5".format(m.group(1))):
        p = os.path.join(d, cand)
        if os.path.exists(p):
            return p
    return None


class Event:
    """One event's data, read once and offered on demand. See the module docstring."""

    def __init__(self, path, truth_path=None):
        self.path = str(path)
        self._f = None            # h5py.File for the event (None for a .npy)
        self._tf = None           # h5py.File that holds the truth/reco groups
        self._wires = None
        self._run_event = False   # False = not yet resolved (None is a valid value)
        self._owned = []          # (handle_or_None, temp_path_or_None) this event made
        low = self.path.lower()

        # --- the wire array --------------------------------------------------
        if low.endswith(".npy") or low.endswith(".npy.gz"):
            p = self.path
            if low.endswith(".gz"):
                p = _gunzip_to_temp(p, ".npy")
                self._own(None, p)
            self._wires = np.load(p, mmap_mode="r")
            # truth/reco for a .npy live in a parallel h5 (explicit or auto)
            tp = truth_path or parallel_truth_path(self.path)
            if tp and os.path.exists(tp):
                self._tf = self._open_h5(tp)
        else:
            self._f = self._open_h5(self.path)
            if "wires/wires" not in self._f:
                raise SystemExit("error: {} has no wires/wires dataset (top-"
                                 "level keys: {})".format(
                                     self.path, ", ".join(self._f.keys())))
            self._wires = self._f["wires/wires"]
            # an explicit --truth overrides the in-file truth; else use this file
            if truth_path and os.path.exists(truth_path):
                self._tf = self._open_h5(truth_path)
            else:
                self._tf = self._f

    def _own(self, handle, tmp):
        """Record a handle / temp file so it's freed by close() and at exit."""
        rec = (handle, tmp)
        self._owned.append(rec)
        _OPEN.append(rec)

    def _open_h5(self, path):
        import h5py
        p, tmp = path, None
        if path.lower().endswith(".gz"):
            p = _gunzip_to_temp(path, ".h5")
            tmp = p
        f = h5py.File(p, "r")
        self._own(f, tmp)
        return f

    # ---- wire array ---------------------------------------------------------
    @property
    def wires(self):
        """2D (channel, tick) array-like: a lazy h5 dataset or an mmap ndarray.
        Slice it (data[c0:c1, t0:t1]) -- do not materialise the whole thing."""
        return self._wires

    @property
    def shape(self):
        return self._wires.shape

    # ---- run / event --------------------------------------------------------
    @property
    def run_event(self):
        """{'run','subrun','event'[, 'time']} or None. From the truth file's
        info/info (newer) or generator/info (older) 4-vector [run,subrun,event,
        unix_time], else parsed from the file name."""
        if self._run_event is not False:
            return self._run_event
        info = None
        if self._tf is not None:
            for cand in ("info/info", "generator/info"):
                if cand in self._tf:
                    info = np.asarray(self._tf[cand], dtype=float).ravel()
                    break
        d = None
        if info is not None and info.size >= 3:
            d = {"run": int(info[0]), "subrun": int(info[1]),
                 "event": int(info[2])}
            if info.size >= 4:
                d["time"] = float(info[3])
        if d is None:
            d = run_event_from_name(self.path)
        self._run_event = d
        return d

    # ---- MC truth groups (raw arrays; truth.py interprets) ------------------
    def generator(self):
        """Raw `generator` group as a dict (pdg, momenta (n,4), positions (n,4),
        processes [list of str], trackids, origins [raveled]), or None if there
        is no readable generator group (raw data, or a .npy with no truth)."""
        g = self._group(self._tf, "generator")
        if g is None:
            return None
        try:
            return dict(
                pdg=np.asarray(g["PDGs"]),
                momenta=np.asarray(g["momenta"], dtype=float),
                positions=np.asarray(g["positions"], dtype=float),
                processes=[p.decode() if isinstance(p, (bytes, bytearray))
                           else str(p) for p in np.asarray(g["processes"])],
                trackids=np.asarray(g["trackids"]),
                origins=(np.asarray(g["origins"]).ravel()
                         if "origins" in g else np.array([])),
            )
        except (KeyError, TypeError, ValueError):
            return None

    def largeant(self):
        """Raw `largeant` (Geant4) group as a dict (PDGs, momenta (n,4), mothers,
        offsets), or None. truth.py uses the mother==0 primaries to tag roles."""
        L = self._group(self._tf, "largeant")
        if L is None:
            return None
        try:
            return dict(
                PDGs=np.asarray(L["PDGs"]),
                momenta=np.asarray(L["momenta"], dtype=float),
                mothers=np.asarray(L["mothers"]),
                offsets=np.asarray(L["offsets"]),
            )
        except (KeyError, TypeError, ValueError):
            return None

    # ---- reco -------------------------------------------------------------
    def tracks(self, max_step_cm=5.0):
        """Reco `reco/tracks` as a list of (M,3) float arrays, ONE array per reco
        track (so len() is the track count), each the track's (x,y,z) cm points.
        reco is present in DATA as well as MC. [] if there is no reco/tracks.

        Each array may carry rows of NaN: a NaN marks a too-large step inside the
        track (a pandora artefact -- a point stored 20-150 cm off its neighbours,
        vs a sub-cm median step), so a drawer lifts the pen there instead of
        ruling a line across the gap. The track stays ONE array either way, so the
        count is unaffected; max_step_cm is the step threshold (None/<=0 keeps
        every track whole). See _nan_break_on_jumps.

        The dump concatenates every track's trajectory points into one flat
        (N,3) array. Two layouts are handled:

        - NEW (preferred): a sibling `reco/starts` gives the start row of each
          track, so the boundaries are EXACT. Each track is
          tracks[starts[k]:starts[k+1]] (the last runs to the end); a -999
          terminator row (if present) is dropped, then the jump-NaN guard runs.

        - OLD (fallback, no starts): invalid points carry the -999 sentinel
          (LArSoft kBogusD) and are the ONLY break between tracks, which the
          dump doesn't always place on the true endpoints. Each maximal run of
          >=2 non-(-999) rows is one track, then the jump-NaN guard runs on it."""
        if self._tf is None or "reco/tracks" not in self._tf:
            return []
        pts = np.asarray(self._tf["reco/tracks"], dtype=float)
        if pts.ndim != 2 or pts.shape[0] == 0 or pts.shape[1] < 3:
            return []
        pts = pts[:, :3]

        # NEW: explicit per-track boundaries -> exact track count. `starts` fixes
        # where one track ENDS and the next begins, but the points WITHIN a single
        # pandora track still sometimes jump (a stored trajectory point 20-150 cm
        # off its neighbours, vs a sub-cm median step), which would draw a long
        # line across the gap. So inside each track we still break the polyline on
        # a step > max_step_cm (via _split_on_jumps) -- the track stays one track,
        # it just isn't drawn across the hole. max_step_cm None/<=0 keeps it whole.
        if "reco/starts" in self._tf:
            starts = np.asarray(self._tf["reco/starts"]).ravel().astype(int)
            starts = starts[(starts >= 0) & (starts < len(pts))]
            if starts.size:
                bounds = list(starts) + [len(pts)]
                segs = []
                for k in range(len(starts)):
                    seg = pts[bounds[k]:bounds[k + 1]]
                    good = seg[~np.any(seg <= -998.0, axis=1)]   # drop -999 terminator/invalid
                    if len(good) >= 2:
                        segs.append(_nan_break_on_jumps(good, max_step_cm))
                return segs

        # OLD fallback: split on -999 sentinels + big jumps.
        bad = np.any(pts <= -998.0, axis=1)   # -999 sentinel in any coordinate
        segs, i, n = [], 0, len(pts)
        while i < n:
            if bad[i]:
                i += 1
                continue
            j = i
            while j < n and not bad[j]:
                j += 1
            if j - i >= 2:
                segs.append(_nan_break_on_jumps(pts[i:j], max_step_cm))
            i = j
        return segs

    # ---- housekeeping -------------------------------------------------------
    @staticmethod
    def _group(f, name):
        if f is None or name not in f:
            return None
        return f[name]

    def close(self):
        """Close handles and remove temp files THIS event opened."""
        for rec in self._owned:
            handle, tmp = rec
            if handle is not None:
                try:
                    handle.close()
                except Exception:
                    pass
            if tmp:
                try:
                    os.unlink(tmp)
                except OSError:
                    pass
            try:
                _OPEN.remove(rec)
            except ValueError:
                pass
        self._owned = []

    def __enter__(self):
        return self

    def __exit__(self, *exc):
        self.close()
        return False
