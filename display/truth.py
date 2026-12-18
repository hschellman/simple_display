#!/usr/bin/env python
# modified using Claude Code with claude-opus-4-8 by H. Schellman on 2026-12-17 at 00:01 UTC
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

The atmospheric-nu files also carry a `largeant` group -- the Geant4 particle
history -- whose PRIMARY tracks (mother == 0) are the particles actually handed
to the detector simulation, i.e. GENIE's post-FSI final state that escapes the
nucleus. We use that to tag each generator particle with a role (see _classify):
the beam/target are 'initial', the particles that leave the nucleus (Geant4-
tracked, plus any final-state nuclear remnant) are 'final', and the rest
(resonances/partons that decayed, FSI-absorbed hadrons, GENIE pseudo) are
'intermediate'. With no `largeant` group (older dumps) the
final state falls back to the PDG-only is_stable() convention.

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
    113: "rho0", 213: "rho+", -213: "rho-", 223: "omega", 331: "etap", 333: "phi",
    321: "K+", -321: "K-", 311: "K0", -311: "K0bar", 130: "K0L", 310: "K0S",
    2212: "p", -2212: "pbar", 2112: "n", -2112: "nbar",
    12: "nu_e", -12: "nubar_e", 14: "nu_mu", -14: "nubar_mu",
    16: "nu_tau", -16: "nubar_tau", 15: "tau-", -15: "tau+",
    # baryon resonances / strange baryons seen in neutrino final states
    2224: "Delta++", 2214: "Delta+", 2114: "Delta0", 1114: "Delta-",
    3122: "Lambda", -3122: "Lambdabar",
    3222: "Sigma+", 3212: "Sigma0", 3112: "Sigma-",
    3322: "Xi0", 3312: "Xi-",
}

# matplotlib mathtext form (renders inline, no external LaTeX needed) so e.g.
# pi0 -> $\pi^0$, pi+ -> $\pi^+$ on the image caption.
PDG_TEX = {
    11: r"$e^-$", -11: r"$e^+$", 13: r"$\mu^-$", -13: r"$\mu^+$",
    22: r"$\gamma$",
    111: r"$\pi^0$", 211: r"$\pi^+$", -211: r"$\pi^-$", 221: r"$\eta$",
    113: r"$\rho^0$", 213: r"$\rho^+$", -213: r"$\rho^-$", 223: r"$\omega$",
    331: r"$\eta'$", 333: r"$\phi$",
    2224: r"$\Delta^{++}$", 2214: r"$\Delta^+$", 2114: r"$\Delta^0$",
    1114: r"$\Delta^-$", 3122: r"$\Lambda$", -3122: r"$\bar{\Lambda}$",
    3222: r"$\Sigma^+$",
    3212: r"$\Sigma^0$", 3112: r"$\Sigma^-$", 15: r"$\tau^-$", -15: r"$\tau^+$",
    16: r"$\nu_\tau$", -16: r"$\bar{\nu}_\tau$",
    321: r"$K^+$", -321: r"$K^-$", 311: r"$K^0$", -311: r"$\bar{K}^0$",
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


# quark flavours (1..6 = d,u,s,c,b,t; 7,8 = b',t') and their charge in units of
# 1/3 e -- used to decode parton / diquark / excited-baryon PDG codes.
_QUARK = {1: "d", 2: "u", 3: "s", 4: "c", 5: "b", 6: "t", 7: "b'", 8: "t'"}
_QCH = {1: -1, 2: 2, 3: -1, 4: 2, 5: -1, 6: 2, 7: -1, 8: 2}
_CHARGE_SUP = {2: "++", 1: "+", 0: "0", -1: "-", -2: "--"}


def is_diquark(code):
    """True for a diquark PDG code: 4 digits nq1 nq2 0 (2S+1), i.e. two quark
    flavours, a zero third digit, and 2S+1 in {1,3} -- e.g. 2103 = (ud)_1."""
    a = abs(int(code))
    return (1000 <= a < 10000 and (a // 10) % 10 == 0
            and (a // 100) % 10 != 0 and (a % 10) in (1, 3))


def is_parton(code):
    """True for a non-hadron parton-level object: a bare quark (|code| 1..8), a
    gluon (21), a hadronisation string/cluster (91..94), or a diquark. These are
    GENIE/Pythia bookkeeping, not observable particles, so the display skips them
    like the GENIE pseudo-particles (see is_unphysical)."""
    a = abs(int(code))
    return a in _QUARK or a == 21 or a in (91, 92, 93, 94) or is_diquark(a)


def _decode_baryon(code):
    """Decode a 3-quark baryon PDG code (nr nL nq1 nq2 nq3 2J+1) to (plain, tex)
    names, or None if `code` is not a baryon. Handles the excited and strange
    states GENIE emits (Sigma*, N*, Delta*, Xi*, Omega) that aren't in PDG_NAMES.

    The symbol comes from the strangeness and spin (nonstrange: N for J=1/2,
    Delta for J=3/2; one s: Sigma(*); two s: Xi(*); three s: Omega); a '*' marks
    an excited state (nr or nL > 0, and the J=3/2 single/double-strange ground
    states Sigma(1385)/Xi(1530)). NOTE a nonstrange J=3/2 excited state is labeled
    Delta* here though it may be an N*; the quark content can't separate them."""
    a = abs(int(code))
    n, nr, nL, q1, q2, q3, nJ = (int(d) for d in "{:07d}".format(a))
    if not (q1 and q2 and q3):
        return None                              # not a 3-quark baryon
    quarks = (q1, q2, q3)
    charge = sum(_QCH.get(q, 0) for q in quarks) // 3
    if code < 0:
        charge = -charge
    J2, ns, exc = nJ - 1, quarks.count(3), (nr > 0 or nL > 0)
    if ns == 0:
        (plain, tex), star = (("Delta", r"\Delta"), exc) if J2 == 3 \
            else (("N", "N"), exc)
    elif ns == 1:
        (plain, tex), star = ("Sigma", r"\Sigma"), (J2 == 3 or exc)
    elif ns == 2:
        (plain, tex), star = ("Xi", r"\Xi"), (J2 == 3 or exc)
    else:
        (plain, tex), star = ("Omega", r"\Omega"), exc
    sup = _CHARGE_SUP.get(charge, str(charge))
    st = "*" if star else ""
    name = "anti-" if code < 0 else ""
    name += "{}{}{}".format(plain, st, sup)
    base = r"\overline{%s}" % tex if code < 0 else tex
    return (name, r"$%s^{%s%s}$" % (base, st, sup))


def _decode_exotic(code):
    """Readable (plain, tex) names for codes not in PDG_NAMES: partons (quark,
    gluon, string, diquark) and excited/strange baryons (via _decode_baryon).
    Returns None if nothing matches (caller then falls back to 'PDG <code>')."""
    code = int(code)
    a, anti = abs(code), code < 0
    if a in _QUARK:
        nm = _QUARK[a]
        return (nm + ("bar" if anti else ""),
                r"$\bar{%s}$" % nm if anti else r"$%s$" % nm)
    if a == 21:
        return ("g", "$g$")
    if a in (91, 92, 93, 94):
        nm = {91: "cluster", 92: "string", 93: "indepFrag", 94: "CMshower"}[a]
        return (nm, nm)
    if is_diquark(a):
        q1, q2, s = (a // 1000) % 10, (a // 100) % 10, (a % 10 - 1) // 2
        f1, f2 = _QUARK.get(q1, "?"), _QUARK.get(q2, "?")
        plain = "{}({}{})_{}".format("anti-" if anti else "", f1, f2, s)
        inner = r"\overline{%s%s}" % (f1, f2) if anti else "%s%s" % (f1, f2)
        return (plain, r"$(%s)_{%d}$" % (inner, s))
    if 1000 <= a < 1000000000:                   # 3-quark baryon (not nuclear)
        return _decode_baryon(code)
    return None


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
    dec = _decode_exotic(code)                    # parton / diquark / excited baryon
    if dec is not None:
        return dec[0]
    return "PDG {}".format(code)


def pdg_tex(code):
    """PDG code -> matplotlib mathtext name (e.g. r'$\\pi^0$'); falls back to the
    decoded parton/baryon tex, then the plain name, so unknown codes still render."""
    code = int(code)
    if code in PDG_TEX:
        return PDG_TEX[code]
    dec = _decode_exotic(code)
    if dec is not None:
        return dec[1]
    return pdg_name(code)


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


def is_unphysical(part):
    """True for non-observable bookkeeping entries that the display skips by
    default (together with the GENIE pseudo-particles): a GENIE pseudo-particle
    (is_pseudo) or a bare parton -- quark, gluon, diquark, hadronisation string
    (is_parton). Excited/strange baryons (Sigma*, N*, Delta*, ...) are REAL and
    not skipped -- they are intermediate particles shown with --show_int."""
    return is_pseudo(part) or is_parton(part["pdg"])


def is_nucleus(code):
    """True for a nuclear PDG code (10-digit 100ZZZAAAI, e.g. Ar40)."""
    return 1000000000 <= int(code) < GENIE_PDG_MIN


# ---- what counts as a "final-state" (stable / trackable) particle ------------
# Where to draw the final-state line is a convention that varies by generator, so
# it lives here as one explicit, editable set: codes NOT in it (and not nuclei)
# are treated as "intermediate" -- still shown, but parenthesised -- while GENIE
# pseudo-particles are hidden (see is_pseudo). To move the cutoff, edit _STABLE.
# These are the long-lived / detector-trackable species (weak decays that travel
# macroscopically are included: K0L/S, Lambda, Sigma+-, Xi, Omega); short-lived
# resonances (rho, omega, eta(prime), phi, Delta, Sigma0, excited baryons) and
# partons (quarks, diquarks, strings) are left out, so they parenthesise.
# pi0 is kept as "stable" by the usual display convention. Antiparticles auto-added.
_STABLE = {
    11, 13,                               # e, mu
    22,                                   # photon
    111, 211,                             # pi0, pi+
    130, 310, 311, 321,                   # K0L, K0S, K0, K+
    2112, 2212,                           # n, p
    12, 14, 16,                           # nu_e, nu_mu, nu_tau
    3112, 3122, 3222, 3312, 3322, 3334,   # Sigma-, Lambda, Sigma+, Xi-, Xi0, Omega-
}
_STABLE |= {-c for c in _STABLE}


def is_stable(part):
    """True if `part` is a final-state (stable / trackable) particle by the
    _STABLE convention above, or a nucleus. False for intermediate species
    (resonances, partons, GENIE pseudo) -- which the display parenthesises."""
    c = int(part["pdg"])
    return is_nucleus(c) or c in _STABLE


def truth_path_for(npy_path):
    """eventX.npy -> its parallel truthX.h5 in the same dir, or None if absent."""
    d, base = os.path.split(str(npy_path))
    m = re.search(r"event(\d+)\.npy$", base)
    if not m:
        return None
    cand = os.path.join(d, "truth{}.h5".format(m.group(1)))
    return cand if os.path.exists(cand) else None


def _momkey(vec):
    """Hashable momentum key (px, py, pz rounded to 0.1 MeV, in GeV) used to
    match a generator particle to a Geant4 primary track by its 3-momentum."""
    v = np.asarray(vec, dtype=float).ravel()
    return (round(float(v[0]), 4), round(float(v[1]), 4), round(float(v[2]), 4))


def load_g4_primaries(h5_path):
    """Multiset (collections.Counter) of (pdg, _momkey) over the Geant4 PRIMARY
    tracks -- `largeant` tracks with mother == 0. These are the particles handed
    to the detector sim, i.e. GENIE's post-FSI final state that leaves the
    nucleus. The momentum is each track's first trajectory point (its production
    momentum), indexed via the CSR `offsets`. Returns None if the file has no
    usable `largeant` group (older dumps) so callers can fall back to is_stable."""
    import h5py
    from collections import Counter
    try:
        with h5py.File(h5_path, "r") as f:
            if "largeant" not in f:
                return None
            L = f["largeant"]
            moth = np.asarray(L["mothers"])
            lpdg = np.asarray(L["PDGs"])
            off = np.asarray(L["offsets"])
            lmom = np.asarray(L["momenta"], dtype=float)
    except (OSError, KeyError, TypeError, IndexError):
        return None
    keys = []
    for i in np.where(moth == 0)[0]:
        keys.append((int(lpdg[i]), _momkey(lmom[int(off[i]), :3])))
    return Counter(keys)


# a target nucleus is (essentially) at rest in the lab: a nuclear PDG code with
# |p| below this (GeV) marks the struck target, listed as initial-state.
_INIT_NUCLEUS_PMAX = 1e-3


def _classify(parts, g4_primaries):
    """Tag each particle dict with role ('initial' | 'final' | 'intermediate')
    and the booleans d['final'], d['initial'].

    final        : what leaves the nucleus -- GENIE's post-FSI final state. A
                   particle is final if its (pdg, momentum) matches a Geant4
                   primary (g4_primaries), or if it is a final-state nucleus (any
                   nuclear remnant that is not the at-rest target). Survivors are
                   listed twice (a pre-FSI copy and an identical post-FSI copy),
                   so each primary is consumed by exactly ONE generator row;
                   walking in reverse lets the post-FSI copy win and leaves the
                   pre-FSI copy 'intermediate'. If g4_primaries is None, fall back
                   to the PDG-only is_stable() flag already on each dict.
    initial      : the incoming beam -- a neutrino NOT in the final state (the
                   probe; any outgoing neutrino/lepton is 'final') and the target
                   nucleus (a nuclear code essentially at rest).
    intermediate : everything else -- resonances/partons that decayed (a mother
                   is here: only its escaping daughters are tracked), hadrons
                   absorbed by final-state interactions, and GENIE pseudo-
                   particles. None of it leaves the nucleus."""
    from collections import Counter
    pool = Counter(g4_primaries) if g4_primaries is not None else None
    for d in reversed(parts):
        if pool is None:
            d["final"] = bool(d.get("stable", False))
            continue
        key = (d["pdg"], _momkey(d["mom"]))
        d["final"] = pool.get(key, 0) > 0
        if d["final"]:
            pool[key] -= 1
    for d in parts:
        c = d["pdg"]
        # a nuclear remnant (Ar39, Cl39, ...) is a stable final-state nucleus;
        # only the at-rest target nucleus is initial-state. Geant4 may not track
        # the slow recoil as a primary, so add moving nuclei to the final state
        # by hand rather than leaving them 'intermediate'.
        target = is_nucleus(c) and d["p"] < _INIT_NUCLEUS_PMAX
        if is_nucleus(c) and not target:
            d["final"] = True
        init = False
        if not d["final"]:
            if abs(c) in (12, 14, 16):          # beam neutrino (the probe)
                init = True
            elif target:                        # target nucleus, at rest
                init = True
        d["initial"] = init
        d["role"] = ("final" if d["final"]
                     else "initial" if init else "intermediate")
    return parts


def load_truth(h5_path):
    """Read the generator group -> list of per-particle dicts.

    Each dict: pdg, name, mom (px,py,pz GeV), p (|p| GeV), E (total GeV),
    m (rest mass GeV), T (kinetic energy E-m, GeV), pos (x,y,z cm), t, process,
    trackid, origin, stable (PDG-only flag), and -- from _classify against the
    Geant4 history -- final, initial, role ('initial'|'final'|'intermediate').
    """
    import h5py
    with h5py.File(h5_path, "r") as f:
        g = f["generator"]
        try:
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
        except:
            print(" No truth info")
            return []
    
    parts = []
    for i in range(len(pdg)):
        if len(org) == 0:
            origin = None
        else:
            origin = int(org[i]) if i < len(org) else int(org[0])
        p = float(np.linalg.norm(mom[i, :3]))
        E = float(mom[i, 3])
        m = float(np.sqrt(max(E * E - p * p, 0.0)))   # rest mass from the 4-vector
        d = dict(
            pdg=int(pdg[i]), name=pdg_name(pdg[i]), tex=pdg_tex(pdg[i]),
            mom=mom[i, :3], p=p, E=E, m=m, T=E - m,   # T = kinetic energy
            pos=pos[i, :3], t=float(pos[i, 3]),
            process=proc[i], trackid=int(trk[i]),
            origin=origin)
        d["stable"] = is_stable(d)   # PDG-only fallback flag (see _STABLE)
        parts.append(d)
    _classify(parts, load_g4_primaries(h5_path))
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
