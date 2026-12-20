#!/usr/bin/env python
# modified using Claude Code with claude-opus-4-8 by H. Schellman on 2026-12-18 at 23:57 UTC
"""
Geometry / timing PARAMETERS for the event display, split out of geometry.py so
every tunable number lives in one place. geometry.py does `from geom_params
import *` and keeps all its logic (placement, channel->position maths); this file
holds only the constants, their provenance, and a dump() to print them.

Primary constants are plain assignments. A few values are DERIVED from them
(X_CATHODE_CM, DRIFT_V_CM_PER_US, PDHD_WALL_X_CM, PDHD_X_VIEW_CM,
OFFSET_BETWEEN_APA_CM) and are computed here too, so changing a primary updates
its dependants automatically.

To retune WITHOUT editing this file, PDHD_X_OFFSET_CM reads an environment
variable of the same name (see _env_float); e.g.
    PDHD_X_OFFSET_CM=35 python draw_wires.py -f <evt> --tiled --geom pdhd ...
Run `python geom_params.py` (or geom_params.dump()) to print the active values.
"""

import os


def _env_float(name, default):
    """A float tunable that an environment variable of the same name can
    override, so a value can be retuned per run WITHOUT editing this file or
    adding a command-line flag, e.g.  PDHD_X_OFFSET_CM=35 python draw_wires.py ...
    An unset/blank/non-numeric value falls back to `default`."""
    v = os.environ.get(name)
    if v is None or str(v).strip() == "":
        return default
    try:
        return float(v)
    except ValueError:
        return default


# ---- exact channel layout -------------------------------------------------
CHANS_PER_APA = 2560
N_APA = 12
# detector_channel ranges per view within one APA
APA_VIEWS = {
    "U": (0, 800),      # induction
    "V": (800, 1600),   # induction
    "X": (1600, 2560),  # collection (labeled 'X', not 'Z', in this data)
}

# ---- detector grids ----------------------------------------------------------
# A grid is just how many APAs tile the detector: the token "AxBxC" in the file
# name (e.g. dune10kt_1x2x6) means 1 (x) x B (y rows) x C (z columns) APAs, and
# n_apa = channels/2560 = B*C. The SAME physical APA / drift cell is shared by
# every grid, so the real-space extents are derived once from the TDR constants
# below (see geometry._grid_extents / _z_centers / _y_centers).
GRIDS = {
    "1x2x6": {"n_apa": 12, "n_yrow": 2, "n_zcol": 6},
    "1x2x2": {"n_apa": 4,  "n_yrow": 2, "n_zcol": 2},
}
DEFAULT_GRID = "1x2x6"

# ---- DUNE geometry / timing constants --------------------------------------
# These are the official online-pointing-utils parameters (parameters/*.dat,
# read there via GET_PARAM_DOUBLE), so x/z here match that code's
# Backtracking.cpp calculate_position() rather than a free fit.
#   timing.time_tick_cm          = 0.082   cm per time tick (drift conversion)
#   geometry.apa_width_cm        = 4.7     APA plane thickness in drift (x)
#   geometry.wire_pitch_collection_cm = 0.479  collection wire pitch (in-plane)
#   geometry.APA_ACTIVE_LENGTH_cm       = 230.0   APA extent along z
TIME_TICK_CM = 0.082              # cm per 'time'/tick (drift distance per tick)
APA_WIDTH_CM = 4.7                # APA thickness along x; half-width offsets |x|
WIRE_PITCH_COLLECTION_CM = 0.479  # collection wire pitch (=230/480; TDR: 4.8 mm)
APA_ACTIVE_LENGTH_CM = 230.0             # APA ACTIVE extent along z (TDR active width)
APA_ACTIVE_HEIGHT_CM = 598.4             # APA ACTIVE extent along y (TDR active height)
#
# Authoritative APA design parameters, DUNE TDR Vol.4 Table 2.3 + its figures
# (iopscience 10.1088/1748-0221/15/08/T08010, see docs/APAspec.md). The physical
# footprint includes the frame (> active); the inter-APA gaps differ in z vs y,
# so APA centre-to-centre pitch is (physical size + gap) per axis.
WIRE_PITCH_INDUCTION_CM = 0.47    # U,V wire pitch (TDR 4.7 mm)
WIRE_PLANE_SPACING_CM = 0.48      # spacing between wire planes (TDR 4.8 mm)
APA_PHYS_LENGTH_CM = 231.6        # physical width along z, incl. frame (TDR 2.316 m)
APA_PHYS_HEIGHT_CM = 634.0        # physical height along y, incl. frame (TDR 6.34 m)
#APA_GAP_Z_CM = 2.9                # horizontal gap between APAs along z (TDR 0.029 m)
APA_GAP_Z_CM = 1. # HMS 12-20-2026 based on visual matching at high z         # plots show offset and look more reasonable with this.

APA_GAP_Y_CM = 3.4                # vertical gap between stacked APAs along y (TDR 0.034 m)
OFFSET_BETWEEN_APA_CM = APA_GAP_Z_CM   # deprecated alias -> APA_GAP_Z_CM
# Drift (x): max drift distance; the anode/APA plane sits at x~0 and charge drifts
# to the cathode, so in this code's |x| = drift + APA_WIDTH_CM/2 convention the
# cathode is at X_CATHODE_CM. Shared by EVERY geometry (FD grids and PDHD), so the
# PDHD anode walls track it too. (TDR nominal is 3.5 m; set to 3.6 m here.)
DRIFT_LENGTH_CM = 360.0           # max drift distance (3.6 m)
X_CATHODE_CM = DRIFT_LENGTH_CM + APA_WIDTH_CM / 2.0   # 362.35 cm; |x| at cathode  [DERIVED]
#
# x is SIGNED: it spans both drift volumes (cathodes at +-x, APA plane at x~0).
# calculate_position() sets |x| = time * TIME_TICK_CM + APA_WIDTH_CM/2 (drift
# distance plus half the APA thickness) -- the collection wire does NOT set x,
# it sets the in-plane z coordinate. The sign comes from which drift volume the
# charge is in:
#     det_chan in [1600, 2080) -> -x volume ;  [2080, 2560) -> +x volume
# so sign(x) = +1 if det_chan >= X_CH_MID else -1.
X_CH_MID = 2080.0                 # collection det_chan at the drift-volume boundary

# Back-compat aliases (older callers used a velocity * tick form; keep them
# consistent with TIME_TICK_CM so drift_distance_cm is unchanged in value).
TICK_US = 0.5                     # nominal sample period of 'time'/tick
DRIFT_V_CM_PER_US = TIME_TICK_CM / TICK_US  # => 0.164 cm/us, matching 0.082/tick  [DERIVED]

# ---- ProtoDUNE-HD (NP04) -----------------------------------------------------
# 4 APAs, two anode walls facing a SINGLE central cathode (the FD has a central
# anode with outer cathodes instead). The x-frame is anchored at the cathode,
# whose x is PDHD_X_OFFSET_CM; the two anode walls sit +-PDHD_WALL_X_CM from it.
#     x = x_wall + sign*(time*TIME_TICK_CM) ,  sign = +1 if det_chan>=2080 else -1
PDHD_N_APA = 4
PDHD_WALL_X_CM = DRIFT_LENGTH_CM  # |x| half-span: each anode wall is this far from the cathode (= drift)  [DERIVED]
# Back to 0.0 (nominal symmetric: cathode at 0, walls +-360). An earlier +30 was
# tried to match the SHARP tracks, but those are cosmics reconstructed at the
# wrong t0 (their drift x is offset by an unknown trigger time), so that match was
# spurious. The in-time BEAM tracks (blurry, lower-left) are the ones to align to.
# Env-overridable (PDHD_X_OFFSET_CM=.. python ...) for retuning once we have the
# beam-track alignment.
PDHD_X_OFFSET_CM = _env_float("PDHD_X_OFFSET_CM", 0.0)  # x of the cathode; shifts cathode + both walls + hits together
PDHD_X_VIEW_CM = PDHD_WALL_X_CM + 40.0  # view half-width about the cathode: walls +-360 + 40 cm margin  [DERIVED]


# names exported by `from geom_params import *` (so geometry.py and its callers
# see every parameter as a bare name / a geom.* attribute). dump() is included.
__all__ = [
    "CHANS_PER_APA", "N_APA", "APA_VIEWS",
    "GRIDS", "DEFAULT_GRID",
    "TIME_TICK_CM", "APA_WIDTH_CM", "WIRE_PITCH_COLLECTION_CM",
    "APA_ACTIVE_LENGTH_CM", "APA_ACTIVE_HEIGHT_CM",
    "WIRE_PITCH_INDUCTION_CM", "WIRE_PLANE_SPACING_CM",
    "APA_PHYS_LENGTH_CM", "APA_PHYS_HEIGHT_CM",
    "APA_GAP_Z_CM", "APA_GAP_Y_CM", "OFFSET_BETWEEN_APA_CM",
    "DRIFT_LENGTH_CM", "X_CATHODE_CM", "X_CH_MID",
    "TICK_US", "DRIFT_V_CM_PER_US",
    "PDHD_N_APA", "PDHD_WALL_X_CM", "PDHD_X_OFFSET_CM", "PDHD_X_VIEW_CM",
    "dump",
]

# Display order + grouping for dump(); each is (heading, [param names]). Any
# exported constant missing from here is still printed under "other" so a newly
# added parameter can never be silently dropped from the dump.
_DUMP_GROUPS = [
    ("channel layout", ["CHANS_PER_APA", "N_APA", "APA_VIEWS", "X_CH_MID"]),
    ("grids", ["GRIDS", "DEFAULT_GRID"]),
    ("timing / drift", ["TIME_TICK_CM", "TICK_US", "DRIFT_V_CM_PER_US",
                        "DRIFT_LENGTH_CM", "X_CATHODE_CM", "APA_WIDTH_CM"]),
    ("APA size (cm)", ["APA_ACTIVE_LENGTH_CM", "APA_ACTIVE_HEIGHT_CM",
                       "APA_PHYS_LENGTH_CM", "APA_PHYS_HEIGHT_CM",
                       "APA_GAP_Z_CM", "APA_GAP_Y_CM", "OFFSET_BETWEEN_APA_CM"]),
    ("wires (cm)", ["WIRE_PITCH_COLLECTION_CM", "WIRE_PITCH_INDUCTION_CM",
                    "WIRE_PLANE_SPACING_CM"]),
    ("ProtoDUNE-HD (NP04)", ["PDHD_N_APA", "PDHD_WALL_X_CM",
                             "PDHD_X_OFFSET_CM", "PDHD_X_VIEW_CM"]),
]


def dump(stream=None):
    """Print every geometry/timing parameter as `name = value`, grouped, so the
    configuration actually in force (including any env override of
    PDHD_X_OFFSET_CM) is visible at a glance. Returns the {name: value} dict."""
    import sys
    out = stream if stream is not None else sys.stdout
    g = globals()
    shown, result = set(), {}

    def emit(name):
        val = g[name]
        shown.add(name)
        result[name] = val
        note = ""
        if name in os.environ and os.environ[name].strip() != "":
            note = "   (env override: {!r})".format(os.environ[name])
        print("  {:<26} = {}{}".format(name, val, note), file=out)

    print("geom_params (active values)", file=out)
    for heading, names in _DUMP_GROUPS:
        print("\n[{}]".format(heading), file=out)
        for name in names:
            if name in g:
                emit(name)
    # catch any exported constant not placed in a group above
    missing = [n for n in __all__ if n not in shown and n != "dump"]
    if missing:
        print("\n[other]", file=out)
        for name in missing:
            emit(name)
    return result


if __name__ == "__main__":
    dump()
