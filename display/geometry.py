#!/usr/bin/env python
# modified using Claude Code with claude-opus-4-8 by H. Schellman on 2026-12-18 04:01 UTC
"""

WARNING - 12-16-26 changed the z gap to 0 cm as it makes the interaction vertex line up with hits

Claude wrote this documentation with checks from me.

I provided the reference to the TDR and the table in docs/APAspec.md

We used simulation of trigger primitives from the official 2025 production
to check the mapping of channels into APA, view and physical location.

Channel <-> (view, APA) <-> real-space geometry for the DUNE 10kt 1x2x6
central-APA sample (dump_wires.npy / the triggerana TP ntuple).

Coordinate system (right-handed), per DUNE HD 1x2x6,

Citation B. Abi et al 2020 JINST 15 T08010
DOI 10.1088/1748-0221/15/08/T08010
 
Fig. 1:  x = drift (short horizontal), y = vertical, z = beam (the long
axis). The APA plane sits at x~0 with cathodes (CPAs) on BOTH +/-x sides, so x
is signed. The "1x2x6" token = 1 (x) x 2 (y) x 6 (z) APAs; the figure's red-box
dimensions (z~14 m, y~12 m, x~7 m) agree with the calibrated GRIDS below. The
collection plane is the paper's "w" (vertical wires along y, measuring z) =
this sample's "X"; u, v are the angled induction planes.


Two conversions live here so the drawing scripts don't duplicate them:

1. decode_channel(channel) -> (apa, view, detector_channel)          [EXACT]
   Verified against the ntuple's channel/detector/detector_channel/view
   branches: 2560 channels per APA, laid out as
       U  (induction)  : detector_channel    0 .. 800
       V  (induction)  : detector_channel  800 .. 1600
       X  (collection) : detector_channel 1600 .. 2560
   with global channel = detector*2560 + detector_channel, so
       apa (detector) = channel // 2560 .

2. real_space(view, apa, detector_channel, time) -> (x, y, z) in cm   [TDR APA
   placement + NOMINAL wire/drift constants -- see caveats below]

Geometry grounding:
   * Central-APA layout: the anode/APA plane is at x~0 and charge drifts along
     +/- x toward the two cathodes at x = +/- X_CATHODE_CM (3.5 m drift).
   * APAs tile a C (z) x 2 (y) grid:  apa = 2*z_column + y_row
         z_column = apa // 2,  y_row = apa % 2   (0 = -y, 1 = +y)
   * APA centres come from the TDR physical footprint + uniform gaps (shared by
     every grid), NOT from per-sample fits -- see APA_Z_CENTERS / APA_Y_CENTERS.
   * x (drift) follows online-pointing-utils calculate_position():
         |x| = time * TIME_TICK_CM + APA_WIDTH_CM/2 , sign from the drift volume
     (reproduces particle_x with ~0 cm mean bias, ~96% sign agreement).

CAVEATS (read before trusting positions):
   - decode_channel and apa_rowcol are EXACT.
   - APA_Z_CENTERS / APA_Y_CENTERS and the grid extents are DERIVED from the TDR
     constants (DUNE TDR Vol.4 Table 2.3, docs/APAspec.md) assuming uniform
     inter-APA gaps; they are not fit to any one sample. A cross-check vs the CC
     1x2x2 truth gave ~0 cm z bias; the +y row sat ~33 cm off the vertex median
     (gaps assumed equal). calibrate_apa_placement() still fits a sample if needed.
   - x uses the official DUNE timing/geometry constants (TIME_TICK_CM,
     APA_WIDTH_CM) from parameters/*.dat. `time` is treated as drift-relative:
     for a continuous/stacked readout where time_start is an ABSOLUTE tick
     count, pass a per-event t0 or |x| overflows the drift volume.
   - y and z are the TDR APA centre; the within-plane wire position (true z for
     X, transverse for the angled U/V inductions) is NOT refined.
"""

import numpy as np

# ---- exact channel layout -------------------------------------------------
CHANS_PER_APA = 2560
N_APA = 12
# detector_channel ranges per view within one APA
APA_VIEWS = {
    "U": (0, 800),      # induction
    "V": (800, 1600),   # induction
    "X": (1600, 2560),  # collection (labeled 'X', not 'Z', in this data)
}

# ---- APA placement -----------------------------------------------------------
# apa = 2*z_column + y_row ; z_column = apa//2 (0..5), y_row = apa%2 (0=-y,1=+y)
# APA_Z_CENTERS / APA_Y_CENTERS are computed further down from the TDR physical
# footprint + uniform inter-APA gap (see apa_centers / _z_centers / _y_centers).
# For reference, the medians fit from this file's true particle positions were
#   z(1x2x6) = [57.6, 330.1, 562.1, 794.3, 1027.2, 1289.5]
#   y(1x2x6) = [-292.5, +293.5]
# (the measured first z-gap, ~272 cm, was wider than the rest, ~232 cm; the TDR
# tiling idealizes every gap as equal -- see the uniform-gap note on apa_centers).

# ---- detector grids ----------------------------------------------------------
# A grid is just how many APAs tile the detector: the token "AxBxC" in the file
# name (e.g. dune10kt_1x2x6) means 1 (x) x B (y rows) x C (z columns) APAs, and
# n_apa = channels/2560 = B*C. The SAME physical APA / drift cell is shared by
# every grid, so the real-space extents ("x","y","z") and APA centres are NOT
# measured per sample -- they are derived once from the TDR constants below (see
# _grid_extents / _z_centers / _y_centers) and filled in after those are defined.
GRIDS = {
    "1x2x6": {"n_apa": 12, "n_yrow": 2, "n_zcol": 6},
    "1x2x2": {"n_apa": 4,  "n_yrow": 2, "n_zcol": 2},
}
DEFAULT_GRID = "1x2x6"


def grid_from_filename(path):
    """Return the 'AxBxC' grid token found in a path, or None."""
    import re
    m = re.search(r"(\d+x\d+x\d+)", str(path))
    return m.group(1) if m else None


def grid_params(grid_or_path):
    """Look up a grid's params by its token or by a filename containing it.
    Falls back to DEFAULT_GRID if nothing matches (with no error)."""
    key = grid_or_path if grid_or_path in GRIDS else grid_from_filename(grid_or_path)
    return GRIDS.get(key, GRIDS[DEFAULT_GRID])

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
APA_GAP_Z_CM = 0          # plots show offset and look more reasonable with this. 

APA_GAP_Y_CM = 3.4                # vertical gap between stacked APAs along y (TDR 0.034 m)
OFFSET_BETWEEN_APA_CM = APA_GAP_Z_CM   # deprecated alias -> APA_GAP_Z_CM
# Drift (x): max drift distance; the anode/APA plane sits at x~0 and charge drifts
# to the cathode, so in this code's |x| = drift + APA_WIDTH_CM/2 convention the
# cathode is at X_CATHODE_CM. Shared by EVERY geometry (FD grids and PDHD), so the
# PDHD anode walls track it too. (TDR nominal is 3.5 m; set to 3.6 m here.)
DRIFT_LENGTH_CM = 360.0           # max drift distance (3.6 m)
X_CATHODE_CM = DRIFT_LENGTH_CM + APA_WIDTH_CM / 2.0   # 362.35 cm; |x| at cathode
#
# x is SIGNED: it spans both drift volumes (cathodes at +-x, APA plane at x~0).
# calculate_position() sets |x| = time * TIME_TICK_CM + APA_WIDTH_CM/2 (drift
# distance plus half the APA thickness) -- the collection wire does NOT set x,
# it sets the in-plane z coordinate. The sign comes from which drift volume the
# charge is in. The collection (X) channel half encodes that sign cleanly
# (verified against this file's true particle_x):
#     det_chan in [1600, 2080) -> -x volume (mean x ~ -165, ~0% positive)
#     det_chan in [2080, 2560) -> +x volume (mean x ~ +165, ~92% positive)
# so sign(x) = +1 if det_chan >= X_CH_MID else -1.  (Note: Backtracking.cpp's
# literal boundary is induction*2+collection = 2560, i.e. always -1, which looks
# like a bug; the data-confirmed split 2080 = induction*2 + collection/2 is the
# per-face boundary used here.)  Induction (U, V) wires WRAP AROUND both APA
# faces, so one channel reads both drift volumes and its x sign is ambiguous
# (half-split mean x only ~ +-26); for U/V the caller must supply drift_sign.
X_CH_MID = 2080.0                 # collection det_chan at the drift-volume boundary

# Back-compat aliases (older callers used a velocity * tick form; keep them
# consistent with TIME_TICK_CM so drift_distance_cm is unchanged in value).
TICK_US = 0.5                     # nominal sample period of 'time'/tick
DRIFT_V_CM_PER_US = TIME_TICK_CM / TICK_US  # => 0.164 cm/us, matching 0.082/tick


# ---- TDR-derived APA placement (shared by every grid) ------------------------
# Centres and extents come from the TDR constants, NOT from per-sample fits, so
# the same physical object is identical across grids. Uniform inter-APA gaps are
# assumed (the real first z-gap looked ~40 cm wider; this idealizes it).
#   z : APA 0's ACTIVE edge at z=0, centre-to-centre pitch = phys length + gap z
#   y : stack centred on y=0,       centre-to-centre pitch = phys height + gap y
#   x : one drift cell, cathodes at +-X_CATHODE_CM
def _z_centers(n_zcol):
    """z-column centres (cm): APA 0's active edge at z=0, uniform TDR pitch."""
    pitch = APA_PHYS_LENGTH_CM + APA_GAP_Z_CM
    return [APA_ACTIVE_LENGTH_CM / 2.0 + i * pitch for i in range(n_zcol)]


def _y_centers(n_yrow):
    """y-row centres (cm): stack centred on y=0, uniform TDR pitch."""
    pitch = APA_PHYS_HEIGHT_CM + APA_GAP_Y_CM
    return [(i - (n_yrow - 1) / 2.0) * pitch for i in range(n_yrow)]


def _grid_extents(n_zcol, n_yrow):
    """(x, y, z) active-volume extents (cm) for a grid, from the APA centres."""
    zc = _z_centers(n_zcol)
    yc = _y_centers(n_yrow)
    x = (-X_CATHODE_CM, X_CATHODE_CM)
    y = (yc[0] - APA_ACTIVE_HEIGHT_CM / 2.0, yc[-1] + APA_ACTIVE_HEIGHT_CM / 2.0)
    z = (0.0, zc[-1] + APA_ACTIVE_LENGTH_CM / 2.0)
    return x, y, z


# fill each grid's extents from the shared TDR geometry
for _g in GRIDS.values():
    _g["x"], _g["y"], _g["z"] = _grid_extents(_g["n_zcol"], _g["n_yrow"])

# Back-compat scalars + default-grid APA centres (all TDR-derived)
DET_X_RANGE = GRIDS[DEFAULT_GRID]["x"]     # drift
DET_Y_RANGE = GRIDS[DEFAULT_GRID]["y"]     # vertical
DET_Z_RANGE = GRIDS[DEFAULT_GRID]["z"]     # beam
APA_Z_CENTERS = _z_centers(GRIDS[DEFAULT_GRID]["n_zcol"])  # per z_column
APA_Y_CENTERS = _y_centers(GRIDS[DEFAULT_GRID]["n_yrow"])  # per y_row (-y, +y)


def decode_channel(channel):
    """channel -> (apa, view, detector_channel).  EXACT.

    Accepts a scalar or a numpy array. For an array, `view` comes back as an
    array of 'U'/'V'/'X' strings.
    """
    channel = np.asarray(channel)
    apa = channel // CHANS_PER_APA
    det_chan = channel % CHANS_PER_APA
    view = np.where(det_chan < 800, "U",
                    np.where(det_chan < 1600, "V", "X"))
    if channel.ndim == 0:
        return int(apa), str(view), int(det_chan)
    return apa.astype(int), view, det_chan.astype(int)


def view_of_detchan(detector_channel):
    """detector_channel (0..2559) -> 'U'/'V'/'X'.  EXACT."""
    dc = int(detector_channel)
    for name, (lo, hi) in APA_VIEWS.items():
        if lo <= dc < hi:
            return name
    raise ValueError("detector_channel out of range: {}".format(dc))


def apa_rowcol(apa):
    """apa -> (z_column, y_row).  EXACT (apa = 2*z_column + y_row)."""
    return int(apa) // 2, int(apa) % 2


def drift_distance_cm(time, t0=0.0):
    """Drift distance (cm) from a tick/time value: TIME_TICK_CM * dt."""
    return TIME_TICK_CM * (np.asarray(time, float) - t0)


def x_sign_of_detchan(detector_channel):
    """+1 / -1 drift-volume sign for a collection ('X') detector_channel.

    +1 if det_chan (mod one APA) >= X_CH_MID (2080), else -1. This is the
    data-confirmed per-face split; see the module notes on X_CH_MID. For
    induction channels the sign is ambiguous, so this is only meaningful for X.
    """
    dc = np.asarray(detector_channel, float) % CHANS_PER_APA
    return np.where(dc >= X_CH_MID, 1.0, -1.0)


def real_space(view, apa, detector_channel, time, drift_sign=None, t0=0.0):
    """(view, apa, detector_channel, time) -> (x, y, z) in cm.

    x (drift) follows online-pointing-utils' calculate_position():
        |x| = time * TIME_TICK_CM + APA_WIDTH_CM/2
    with the sign from which drift volume the charge is in. For the collection
    ('X') view that sign is read from the channel half (x_sign_of_detchan); for
    induction (U, V) the sign is ambiguous, so pass drift_sign (default +1).
    y and z come from the TDR APA centre (APA fixes the z-slab, y-row); the
    within-plane wire position is not refined here.
    """
    z_col, y_row = apa_rowcol(apa)
    z = APA_Z_CENTERS[z_col]
    y = APA_Y_CENTERS[y_row]

    x_mag = drift_distance_cm(time, t0) + APA_WIDTH_CM / 2.0

    if view == "X":
        sign = x_sign_of_detchan(detector_channel)
    else:
        sign = +1.0 if drift_sign is None else drift_sign
    x = sign * x_mag
    return x, y, z


def collection_z(detector, detector_channel, grid_or_path=DEFAULT_GRID):
    """z (cm, beam) of a collection ('X') TP from its APA + wire.

    Ports online-pointing-utils calculate_position()'s collection z, but anchors
    each APA's wire 0 to the calibrated APA z-centre (apa_centers) so it shares
    the frame used by the particle display. Each APA's 960 collection channels
    are two drift faces of 480 wires; BOTH faces map to the same 0..APA_ACTIVE_LENGTH_CM
    wire range, so det_chan and det_chan+480 give the same z. Scalar or array in,
    array out. (Induction U/V have no clean per-TP z and are not handled here.)
    """
    det = np.asarray(detector, int)
    dch = np.asarray(detector_channel, float)
    zc, _ = apa_centers(grid_or_path)
    zc = np.asarray(zc, float)
    z_start = zc[det // 2] - APA_ACTIVE_LENGTH_CM / 2.0           # APA's low-z edge
    wires_per_face = (CHANS_PER_APA - 1600) // 2           # 960/2 = 480
    z_off = ((dch - 1600) % wires_per_face) * WIRE_PITCH_COLLECTION_CM
    return z_start + z_off


def apa_centers(grid_or_path=DEFAULT_GRID):
    """(z_column_centers, y_row_centers) in cm for a grid token or file name.

    Derived from the shared TDR geometry (see _z_centers / _y_centers): z-columns
    are anchored with APA 0's active edge at z=0 and tiled on the physical z-pitch
    (APA_PHYS_LENGTH_CM + APA_GAP_Z_CM); y-rows are centred on y=0 and tiled on
    the physical y-pitch (APA_PHYS_HEIGHT_CM + APA_GAP_Y_CM). Uniform gaps.
    """
    key = grid_or_path if grid_or_path in GRIDS else grid_from_filename(grid_or_path)
    g = GRIDS.get(key, GRIDS[DEFAULT_GRID])
    return _z_centers(g["n_zcol"]), _y_centers(g["n_yrow"])


def apa_grid_lines(grid_or_path=DEFAULT_GRID):
    """APA boundary positions for overlaying on Z-X / Z-Y real-space plots.

    Returns a dict:
        z_slabs      : (lo, hi) z-extent per column, ACTIVE   (APA_ACTIVE_LENGTH_CM)
        y_slabs      : (lo, hi) y-extent per row,    ACTIVE   (APA_ACTIVE_HEIGHT_CM)
        z_slabs_phys : (lo, hi) z-extent per column, PHYSICAL (APA_PHYS_LENGTH_CM)
        y_slabs_phys : (lo, hi) y-extent per row,    PHYSICAL (APA_PHYS_HEIGHT_CM)
        x_range      : (lo, hi) full drift extent (cathode to cathode)
        anode_x      : 0.0  -- APA / anode plane in x (both drift volumes meet)
    The active slab is the sensitive wire area; the physical slab adds the frame
    (and so slightly overlaps/exceeds the active extent). Pair a column z_slab
    with a row y_slab (active) or their _phys counterparts to get an APA box in
    the Z-Y view; draw z-edges as vertical lines on Z-X.
    """
    zc, yc = apa_centers(grid_or_path)

    def slab(c, w):
        return (c - w / 2.0, c + w / 2.0)

    return {"z_slabs":      [slab(c, APA_ACTIVE_LENGTH_CM) for c in zc],
            "y_slabs":      [slab(c, APA_ACTIVE_HEIGHT_CM) for c in yc],
            "z_slabs_phys": [slab(c, APA_PHYS_LENGTH_CM) for c in zc],
            "y_slabs_phys": [slab(c, APA_PHYS_HEIGHT_CM) for c in yc],
            "x_range": GRIDS.get(
                grid_or_path if grid_or_path in GRIDS
                else grid_from_filename(grid_or_path), GRIDS[DEFAULT_GRID])["x"],
            "anode_x": 0.0}


# ============================================================================
# ProtoDUNE-HD (NP04) geometry -- CERN APA beam test (run 028006 etc.)
# ============================================================================
# The SAME APA hardware as the FD is reused here (CHANS_PER_APA, APA_VIEWS,
# WIRE_PITCH_COLLECTION_CM, TIME_TICK_CM, APA_ACTIVE_LENGTH_CM), but the four APAs
# are arranged as the INVERSE of the FD: two anode walls at x = +-PDHD_WALL_X_CM
# facing a SINGLE central cathode at x = 0 (the FD has a central anode at x~0 with
# outer cathodes). Decode (shared with the FD):
#     apa    = channel // 2560                      (0..3)
#     z_slab = apa // 2  -> 0 upstream (edge z=0), 1 downstream (edge z=230 cm)
#     wall   = apa % 2   -> 0 Beam-Right (-x), 1 Beam-Left (+x)
# Collection z is anchored to the SLAB EDGE (not the APA active centre):
#     z = z_slab*APA_ACTIVE_LENGTH_CM + ((det_chan-1600) % 480) * pitch
# Drift x uses the SAME per-face sign split as the FD (boundary X_CH_MID=2080),
# offset onto the wall instead of the x=0 anode:
#     x = x_wall + sign*(time*TIME_TICK_CM) ,  sign = +1 if det_chan>=2080 else -1
# So on a -x wall the +face (2080..) is cathode-facing (real) and the -face the
# wall-facing ghost (|x|>360); on a +x wall it is reversed. The view is clipped to
# +-PDHD_X_VIEW_CM (walls +-360 + margin), dropping the wall-facing ghosts; the
# charge is still drawn, so raise PDHD_X_VIEW_CM (e.g. 2*DRIFT_LENGTH_CM = 720) to
# see both faces for a mapping check. See docs/PDHD-geometry.md (author's mapping).
PDHD_N_APA = 4
PDHD_WALL_X_CM = DRIFT_LENGTH_CM        # |x| of each anode wall (= drift); cathode at x=0
PDHD_X_VIEW_CM = PDHD_WALL_X_CM + 40.0  # view half-width: walls +-360 + 40 cm margin


def resolve_geom_kind(geom=None, path=None):
    """Detector-geometry selector. Explicit `geom` wins ('fd'/'pdhd' + aliases);
    else an AxBxC grid token in `path` means 'fd'; else default 'fd'. Channel
    count is deliberately NOT used -- FD 1x2x2 and PDHD both have 4 APAs."""
    if geom:
        g = str(geom).strip().lower()
        if g in ("pdhd", "np04", "np04hd", "protodune-hd", "protodune_hd"):
            return "pdhd"
        return "fd"            # 'fd', 'hd', a grid token, anything else -> FD
    return "fd"


def pdhd_apa_place(apa):
    """PDHD apa (0..3) -> (z_slab, wall, z_edge_cm, x_wall_cm).  EXACT."""
    a = int(apa)
    z_slab, wall = a // 2, a % 2
    z_edge = z_slab * APA_ACTIVE_LENGTH_CM
    x_wall = -PDHD_WALL_X_CM if wall == 0 else PDHD_WALL_X_CM
    return z_slab, wall, z_edge, x_wall


def tiled_placement(kind, grid, apa):
    """Per-APA placement for the collection 'tiled' real-space view, unified for
    both geometries so draw_tiled can run one drawing loop. Returns a dict:
        panel   : which stacked strip this APA draws in (FD: y-row; PDHD: 0)
        z0      : APA low-z ACTIVE edge (cm)
        zc      : APA z centre (cm)
        x_anode : x of the readout plane the drift fans out from (FD: 0; PDHD +-wall)
    Faces are the shared [( -1600..2080 -> sign -1 ),( 2080..2560 -> sign +1 )]:
    a face's charge is drawn from x_anode in the sign*drift direction."""
    half = APA_ACTIVE_LENGTH_CM / 2.0
    if kind == "pdhd":
        _, _, z_edge, x_wall = pdhd_apa_place(apa)
        return {"panel": 0, "z0": z_edge, "zc": z_edge + half, "x_anode": x_wall}
    zc, _ = apa_centers(grid)
    col, row = apa_rowcol(apa)
    return {"panel": row, "z0": zc[col] - half, "zc": zc[col], "x_anode": 0.0}


def tiled_frame(kind, grid, n_apa):
    """Panel/line/view metadata for the collection 'tiled' view (both geometries).
        panel_order  : panel keys top->bottom
        panel_center : {panel: y-centre cm} (for the FD row label; 0 for PDHD)
        panel_label  : f(panel, centre) -> y-axis label
        hlines       : [(x_cm, role)] horizontal reference lines (role in
                       {'cathode','anode','wall'}) drawn in every panel
        x_view,z_view: default (lo,hi) view limits (cm)
        single_panel : True if --peak should NOT restrict to one panel (PDHD)
    """
    if kind == "pdhd":
        n_slab = (n_apa + 1) // 2
        return {
            "panel_order": [0],
            "panel_center": {0: 0.0},
            "panel_label": lambda p, c: "drift x (cm)",
            "hlines": [(0.0, "cathode"),
                       (-PDHD_WALL_X_CM, "wall"), (PDHD_WALL_X_CM, "wall")],
            "x_view": (-PDHD_X_VIEW_CM, PDHD_X_VIEW_CM),
            "z_view": (0.0, n_slab * APA_ACTIVE_LENGTH_CM),
            "single_panel": True,
        }
    zc, yc = apa_centers(grid)
    n_yrow = len(yc)
    return {
        "panel_order": list(range(n_yrow - 1, -1, -1)),
        "panel_center": {r: yc[r] for r in range(n_yrow)},
        "panel_label": lambda p, c: "y-row {} ({:+.0f} cm)\ndrift x (cm)".format(p, c),
        "hlines": [(0.0, "anode"),
                   (-X_CATHODE_CM, "cathode"), (X_CATHODE_CM, "cathode")],
        "x_view": (-X_CATHODE_CM, X_CATHODE_CM),
        "z_view": (0.0, (zc[-1] + APA_ACTIVE_LENGTH_CM / 2.0) if len(zc) else 0.0),
        "single_panel": False,
    }


def calibrate_apa_placement(ntuple_path, tree="tps"):
    """Recompute APA_Z_CENTERS / APA_Y_CENTERS (and the collection x slope)
    from an ntuple's true particle positions. Returns a dict; prints a summary.
    Requires ROOT. Use this if you move to a different geometry/sample.
    """
    import ROOT
    df = ROOT.RDataFrame(tree, ntuple_path)
    df = df.Define("vcode", 'view=="X"?2:-1')
    c = df.AsNumpy(["detector", "detector_channel", "vcode",
                    "particle_x", "particle_y", "particle_z"])
    det = c["detector"].astype(int)
    dch = c["detector_channel"].astype(float)
    vc = c["vcode"].astype(int)
    x = c["particle_x"].astype(float)
    y = c["particle_y"].astype(float)
    z = c["particle_z"].astype(float)

    zc = [np.median(z[det == 2 * col]) for col in range(6)]
    yr = [np.median(y[det % 2 == row]) for row in (0, 1)]
    mx = (vc == 2)
    slope = np.polyfit(dch[mx], x[mx], 1)[0]
    out = {"APA_Z_CENTERS": zc, "APA_Y_CENTERS": yr, "X_PITCH_CM": float(slope)}
    print("APA_Z_CENTERS =", [round(v, 1) for v in zc])
    print("APA_Y_CENTERS =", [round(v, 1) for v in yr])
    print("collection x slope (cm/chan) =", round(float(slope), 4))
    return out


if __name__ == "__main__":
    # quick self-check of the exact decode
    for ch in (0, 799, 800, 1599, 1600, 2559, 2560, 30719):
        apa, view, dc = decode_channel(ch)
        print("channel {:6d} -> APA {:2d}  view {}  det_chan {:4d}  (z_col,y_row)={}"
              .format(ch, apa, view, dc, apa_rowcol(apa)))
