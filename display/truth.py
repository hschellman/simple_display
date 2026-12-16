#!/usr/bin/env python
# modified using Claude Code with claude-opus-4-8 by H. Schellman on 2026-12-16 at 21:38 UTC
"""
Generator-level truth for the .npy event images.

Each eventX.npy has a parallel truthX.h5 (same directory) written by the sim,
with a `generator` group holding the generator-level particle(s):

    generator/PDGs       (n,)    int64   PDG code per particle
    generator/momenta    (n,4)   float64 (px, py, pz, E) in GeV
    generator/positions  (n,4)   float64 (x, y, z, t)  -- vertex, cm & (ns?)
    generator/nparts     (1,)    int64   number of particles (event-level)
    generator/origins    (1,)    int64   origin code (event-level; 4 = gun)
    generator/processes  (n,)    object  e.g. b'primary'
    generator/trackids   (n,)    int64   generator track id

A single-particle gun stores one particle; a real neutrino interaction (e.g.
the atmospheric-nu sample) stores the WHOLE final state at the vertex -- the
incoming neutrino, the struck/recoil nucleus (nuclear PDG 100ZZZAAA0), real
final-state hadrons/leptons, and GENIE pseudo-particles (2000000xxx). They all
share one position (the interaction vertex). Note nparts/origins are length-1
(event-level) while the per-particle arrays have length n.

This module turns that into python dicts, a one-line caption, and the pieces
for a right-side truth table on the display. Positions are the true vertex in
the same frame as geometry.py (x = drift, y = vertical, z = beam). No ROOT /
geometry dependency -- just h5py + numpy.
"""

import os
import re

import numpy as np

# Z -> element symbol, for decoding nuclear PDG codes (100ZZZAAAI). Covers the
# light nuclei seen in an argon target (Ar, Cl, S, ... down to free p/n); an
# unknown Z falls back to 'Z<nn>'.
_ELEMENTS = {
    1: "H", 2: "He", 3: "Li", 4: "Be", 5: "B", 6: "C", 7: "N", 8: "O",
    9: "F", 10: "Ne", 11: "Na", 12: "Mg", 13: "Al", 14: "Si", 15: "P",
    16: "S", 17: "Cl", 18: "Ar", 19: "K", 20: "Ca", 21: "Sc", 22: "Ti",
    23: "V", 24: "Cr", 25: "Mn", 26: "Fe",
}

# common PDG codes seen in this single-particle sample (extend as needed)
PDG_NAMES = {
    11: "e-", -11: "e+", 13: "mu-", -13: "mu+", 22: "gamma",
    111: "pi0", 211: "pi+", -211: "pi-", 221: "eta",
    321: "K+", -321: "K-", 311: "K0", 130: "K0L", 310: "K0S",
    2212: "p", -2212: "pbar", 2112: "n", -2112: "nbar",
    12: "nu_e", -12: "nubar_e", 14: "nu_mu", -14: "nubar_mu",
    16: "nu_tau", -16: "nubar_tau", 15: "tau-", -15: "tau+",
    # baryon resonances / strange baryons seen in neutrino final states
    2224: "Delta++", 2214: "Delta+", 2114: "Delta0", 1114: "Delta-",
    3122: "Lambda", 3222: "Sigma+", 3212: "Sigma0", 3112: "Sigma-",
    3322: "Xi0", 3312: "Xi-",
}

# matplotlib mathtext form (renders inline, no external LaTeX needed) so e.g.
# pi0 -> $\pi^0$, pi+ -> $\pi^+$ on the image caption.
PDG_TEX = {
    11: r"$e^-$", -11: r"$e^+$", 13: r"$\mu^-$", -13: r"$\mu^+$",
    22: r"$\gamma$",
    111: r"$\pi^0$", 211: r"$\pi^+$", -211: r"$\pi^-$", 221: r"$\eta$",
    2224: r"$\Delta^{++}$", 2214: r"$\Delta^+$", 2114: r"$\Delta^0$",
    1114: r"$\Delta^-$", 3122: r"$\Lambda$", 3222: r"$\Sigma^+$",
    3212: r"$\Sigma^0$", 3112: r"$\Sigma^-$", 15: r"$\tau^-$", -15: r"$\tau^+$",
    16: r"$\nu_\tau$", -16: r"$\bar{\nu}_\tau$",
    321: r"$K^+$", -321: r"$K^-$", 311: r"$K^0$",
    130: r"$K^0_L$", 310: r"$K^0_S$",
    2212: r"$p$", -2212: r"$\bar{p}$", 2112: r"$n$", -2112: r"$\bar{n}$",
    12: r"$\nu_e$", -12: r"$\bar{\nu}_e$",
    14: r"$\nu_\mu$", -14: r"$\bar{\nu}_\mu$",
}

# GENIE internal pseudo-particles (PDG 2000000xxx) -- not physical particles but
# bookkeeping objects GENIE writes into the event record (binding energy, the
# hadronic system, intermediate nucleon clusters, the compound nuclear remnant).
# Keyed by the last digits (code - 2000000000). See GENIE PDGCodes.h.
_GENIE_PSEUDO = {
    1: "HadrSyst",     # kPdgHadronicSyst  -- the whole hadronic system
    2: "HadrBlob",     # kPdgHadronicBlob  -- unmodelled hadronic blob
    101: "bindino",    # kPdgBindino       -- carries nuclear binding energy
    200: "clstNN", 201: "clstNP", 202: "clstPP",   # 2-nucleon clusters
    300: "nuclRemn",   # kPdgCompNuclCluster -- compound nuclear remnant
}


def pdg_name(code):
    """PDG code -> short plain name.

    Known particles come from PDG_NAMES. A nuclear code (10-digit 100ZZZAAAI)
    decodes to element+mass, e.g. 1000180400 -> 'Ar40', 1000170390 -> 'Cl39'.
    A GENIE pseudo-particle (2000000xxx) gets its GENIE name (HadrBlob, bindino,
    nuclRemn, ...) or 'genie<nnn>' if unlisted. Anything else -> 'PDG <code>'."""
    code = int(code)
    if code in PDG_NAMES:
        return PDG_NAMES[code]
    if 1000000000 <= code < 2000000000:          # nuclear code 100ZZZAAAI
        a = (code // 10) % 1000                   # mass number A
        z = (code // 10000) % 1000                # proton number Z
        return "{}{}".format(_ELEMENTS.get(z, "Z{}".format(z)), a)
    if code >= 2000000000:                        # GENIE pseudo-particle
        tail = code - 2000000000
        return _GENIE_PSEUDO.get(tail, "genie{}".format(tail))
    return "PDG {}".format(code)


def pdg_tex(code):
    """PDG code -> matplotlib mathtext name (e.g. r'$\\pi^0$'); falls back to
    the plain name so unknown codes still render."""
    return PDG_TEX.get(int(code), pdg_name(code))


def run_event_from_h5(h5_path):
    """Read run/subrun/event from a truth h5's `generator/info` dataset, the
    authoritative source when present.

    info is a 4-vector [run, subrun, event, unix_time]; the event is the real
    (1-based) art event number, not the dump's file index. Returns
    {'run','subrun','event','time'} (time omitted if absent), or None if the
    file has no `generator/info` (older dumps) or can't be read."""
    import h5py
    try:
        with h5py.File(h5_path, "r") as f:
            if "generator/info" not in f:
                return None
            info = np.asarray(f["generator/info"], dtype=float).ravel()
    except (OSError, KeyError, TypeError):
        return None
    if info.size < 3:
        return None
    d = {"run": int(info[0]), "subrun": int(info[1]), "event": int(info[2])}
    if info.size >= 4:
        d["time"] = float(info[3])
    return d


def run_event_for(path):
    """Best-effort (run, subrun, event) read off a dump file name -- the
    fallback for older files whose h5 has no `generator/info` (see
    run_event_from_h5, which should be tried first).

    The file name is parsed as:
      - event  : the trailing _event_N (or eventN) index -- the dump's event
                 index within the file set.
      - run/subrun : in the official production names, the two integers right
                 after the detector-grid token (..._1x2x6_<run>_<subrun>_...).
                 The simple single-particle names have none -> left as None.
    Returns {'run':.., 'subrun':.., 'event':..} (None for any missing field),
    or None if nothing parseable."""
    base = os.path.basename(str(path))
    ev = None
    # the dump index N appears as _event_N in the .npy name and _truth_N in the
    # parallel .h5 name -- accept either so run/event resolves from whichever
    # path is passed in.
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


def vertex_of(parts):
    """Interaction vertex (x, y, z) in cm -- the shared primary position (all
    generator particles sit at the vertex). None if no particles."""
    return tuple(float(v) for v in parts[0]["pos"]) if parts else None


# PDG codes at/above this are GENIE internal pseudo-particles (HadrBlob, bindino,
# nuclRemn, ...), not physical particles -- see _GENIE_PSEUDO.
GENIE_PDG_MIN = 2000000000


def is_pseudo(part):
    """True if `part` is a GENIE pseudo-particle (PDG >= GENIE_PDG_MIN)."""
    return int(part["pdg"]) >= GENIE_PDG_MIN


def strip_pseudo(parts):
    """Return `parts` with the GENIE pseudo-particles removed (physical particles,
    the incoming nu and the recoil nucleus are kept)."""
    return [q for q in parts if not is_pseudo(q)]


def truth_path_for(npy_path):
    """eventX.npy -> its parallel truthX.h5 in the same dir, or None if absent."""
    d, base = os.path.split(str(npy_path))
    m = re.search(r"event(\d+)\.npy$", base)
    if not m:
        return None
    cand = os.path.join(d, "truth{}.h5".format(m.group(1)))
    return cand if os.path.exists(cand) else None


def load_truth(h5_path):
    """Read the generator group -> list of per-particle dicts.

    Each dict: pdg, name, mom (px,py,pz GeV), p (|p| GeV), E (GeV),
    pos (x,y,z cm), t, process, trackid, origin.
    """
    import h5py
    with h5py.File(h5_path, "r") as f:
        g = f["generator"]
        pdg = np.asarray(g["PDGs"])
        mom = np.asarray(g["momenta"], dtype=float)       # (n,4)
        pos = np.asarray(g["positions"], dtype=float)     # (n,4)
        proc = [p.decode() if isinstance(p, (bytes, bytearray)) else str(p)
                for p in np.asarray(g["processes"])]
        trk = np.asarray(g["trackids"])
        # origins is event-level (length 1) in multi-particle files but was
        # per-particle in the single-gun ones; ravel and index safely so both
        # work (don't assume len(origins) == len(pdg)).
        org = np.asarray(g["origins"]).ravel() if "origins" in g else np.array([])
    parts = []
    for i in range(len(pdg)):
        if len(org) == 0:
            origin = None
        else:
            origin = int(org[i]) if i < len(org) else int(org[0])
        parts.append(dict(
            pdg=int(pdg[i]), name=pdg_name(pdg[i]), tex=pdg_tex(pdg[i]),
            mom=mom[i, :3], p=float(np.linalg.norm(mom[i, :3])),
            E=float(mom[i, 3]),
            pos=pos[i, :3], t=float(pos[i, 3]),
            process=proc[i], trackid=int(trk[i]),
            origin=origin))
    return parts


def describe(parts, tex=False):
    """Short caption string for a list of truth particles: just the particle
    type and |p|, e.g. 'pi0  p = 0.710 GeV' (or '' if empty). With tex=True the
    particle name is matplotlib mathtext (e.g. '$\\pi^0$') for the image; the
    momentum (p, GeV) is also italicised then."""
    key, plabel = ("tex", "$p$") if tex else ("name", "p")
    # comma + wide gap so e.g. "pi+,   p = .." doesn't read as the process pi+p
    bits = ["{},    {} = {:.3f} GeV".format(q[key], plabel, q["p"]) for q in parts]
    return "        |        ".join(bits)


def caption_for_npy(npy_path, truth_path=None):
    """Truth caption for an eventX.npy: load its truthX.h5 (or an explicit
    truth_path) and format it. Returns None if no truth file is found."""
    tp = truth_path or truth_path_for(npy_path)
    if not tp or not os.path.exists(tp):
        return None
    return describe(load_truth(tp))


if __name__ == "__main__":
    import sys
    for a in sys.argv[1:]:
        tp = a if a.endswith(".h5") else truth_path_for(a)
        print(a, "->", tp)
        if tp:
            print("   ", describe(load_truth(tp)))
