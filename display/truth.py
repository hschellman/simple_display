#!/usr/bin/env python
# modified using Claude Code with claude-opus-4-8 by H. Schellman on 2026-12-15 at 21:46 UTC
"""
Generator-level truth for the .npy event images.

Each eventX.npy has a parallel truthX.h5 (same directory) written by the sim,
with a `generator` group holding the primary particle(s):

    generator/PDGs       (n,)    int64   PDG code per particle
    generator/momenta    (n,4)   float64 (px, py, pz, E) in GeV
    generator/positions  (n,4)   float64 (x, y, z, t)  -- vertex, cm & (ns?)
    generator/nparts     (1,)    int64   number of particles
    generator/origins    (n,)    int64   origin code (4 = single-particle gun)
    generator/processes  (n,)    object  e.g. b'primary'
    generator/trackids   (n,)    int64   generator track id

This module turns that into python dicts and a one-line caption for the display.
Positions are the true vertex in the same frame as geometry.py (x = drift, y =
vertical, z = beam). No ROOT / geometry dependency -- just h5py + numpy.
"""

import os
import re

import numpy as np

# common PDG codes seen in this single-particle sample (extend as needed)
PDG_NAMES = {
    11: "e-", -11: "e+", 13: "mu-", -13: "mu+", 22: "gamma",
    111: "pi0", 211: "pi+", -211: "pi-",
    321: "K+", -321: "K-", 311: "K0", 130: "K0L", 310: "K0S",
    2212: "p", -2212: "pbar", 2112: "n", -2112: "nbar",
    12: "nu_e", -12: "nubar_e", 14: "nu_mu", -14: "nubar_mu",
}

# matplotlib mathtext form (renders inline, no external LaTeX needed) so e.g.
# pi0 -> $\pi^0$, pi+ -> $\pi^+$ on the image caption.
PDG_TEX = {
    11: r"$e^-$", -11: r"$e^+$", 13: r"$\mu^-$", -13: r"$\mu^+$",
    22: r"$\gamma$",
    111: r"$\pi^0$", 211: r"$\pi^+$", -211: r"$\pi^-$",
    321: r"$K^+$", -321: r"$K^-$", 311: r"$K^0$",
    130: r"$K^0_L$", 310: r"$K^0_S$",
    2212: r"$p$", -2212: r"$\bar{p}$", 2112: r"$n$", -2112: r"$\bar{n}$",
    12: r"$\nu_e$", -12: r"$\bar{\nu}_e$",
    14: r"$\nu_\mu$", -14: r"$\bar{\nu}_\mu$",
}


def pdg_name(code):
    """PDG code -> short plain name, falling back to 'PDG <code>'."""
    return PDG_NAMES.get(int(code), "PDG {}".format(int(code)))


def pdg_tex(code):
    """PDG code -> matplotlib mathtext name (e.g. r'$\\pi^0$'); falls back to
    the plain name so unknown codes still render."""
    return PDG_TEX.get(int(code), pdg_name(code))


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
        org = np.asarray(g["origins"]) if "origins" in g else [None] * len(pdg)
    parts = []
    for i in range(len(pdg)):
        parts.append(dict(
            pdg=int(pdg[i]), name=pdg_name(pdg[i]), tex=pdg_tex(pdg[i]),
            mom=mom[i, :3], p=float(np.linalg.norm(mom[i, :3])),
            E=float(mom[i, 3]),
            pos=pos[i, :3], t=float(pos[i, 3]),
            process=proc[i], trackid=int(trk[i]),
            origin=(int(org[i]) if org[i] is not None else None)))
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
