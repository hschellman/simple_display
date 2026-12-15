#!/usr/bin/env python
# modified using Claude Code with claude-opus-4-8 by H. Schellman on 2026-12-15 at 20:03 UTC
"""
Real-space event display from a triggerana TP ntuple: Z-X and Z-Y projections.

Unlike draw_wires.py (which draws the channel x tick ADC image), this reads the
'tps' TTree of a triggerana ROOT file and plots trigger primitives at their
true spatial coordinates (particle_x, particle_y, particle_z, in cm), optionally
charge-weighted (adc_integral). It makes the two standard LArTPC projections
side by side:
    left  : Z (beam) vs X (drift / transverse horizontal, +-377 cm)
    right : Z (beam) vs Y (vertical, +-625 cm)
with z along the horizontal axis of both.

Coordinate convention in this sample (verified against the ntuple): the six
APAs tile z (0..~1420 cm); within an APA the collection ('X') wires measure x.
"""

import argparse
import numpy as np
import matplotlib.pyplot as plt

DEFAULT_FILE = ("/Users/claudette/mysnb/data/central/output/sig/"
                "prodbackground_radiological_decay0_dune10kt_1x2x6_centralAPA__"
                "trg_mc_2025a_tpg__tpg_dune10kt_1x2x6__reco__v10_12_01d01__"
                "triggerana_dune10kt_1x2x6__v10_12_01d01__ntuple__CENTRAL_prod_"
                "l005000_20251126T010938_c0_tpstream_cnvrt_s0_l502_tps.root")


def load_tps(path, tree="tps", event=None, weight="adc_integral", view=None):
    """Read x/y/z (and optional weight) from the TP ntuple with RDataFrame.

    Returns dict with arrays x, y, z, w (w is None if weight is 'none').
    """
    import ROOT
    df = ROOT.RDataFrame(tree, path)
    if event is not None:
        df = df.Filter("event == {}".format(int(event)))
    if view is not None:
        df = df.Filter('view == "{}"'.format(view))
    cols = ["particle_x", "particle_y", "particle_z", "detector",
            "detector_channel", "view", "time_start", "samples_over_threshold"]
    if weight and weight.lower() != "none":
        cols.append(weight)
    a = df.AsNumpy(cols)
    out = {
        "x": a["particle_x"].astype(np.float64),
        "y": a["particle_y"].astype(np.float64),
        "z": a["particle_z"].astype(np.float64),
        "det": a["detector"].astype(np.int64),
        "dch": a["detector_channel"].astype(np.float64),
        "view": a["view"],
        "t": a["time_start"].astype(np.float64),
        "sot": a["samples_over_threshold"].astype(np.float64),
        "w": (a[weight].astype(np.float64)
              if weight and weight.lower() != "none" else None),
    }
    return out


def load_all(path, tree="tps", weight="adc_integral"):
    """Read every TP once (x/y/z, run, event, optional weight) in tree order,
    so a FileMap's [lo,hi] indices slice directly into these arrays. For the
    stepper: load once, page through events without re-reading the file.
    """
    import ROOT
    cols = ["particle_x", "particle_y", "particle_z", "run", "event",
            "detector", "detector_channel", "view", "time_start",
            "samples_over_threshold"]
    if weight and weight.lower() != "none":
        cols.append(weight)
    a = ROOT.RDataFrame(tree, path).AsNumpy(cols)
    return {
        "x": a["particle_x"].astype(np.float64),
        "y": a["particle_y"].astype(np.float64),
        "z": a["particle_z"].astype(np.float64),
        "run": a["run"].astype(np.int64),
        "event": a["event"].astype(np.int64),
        "det": a["detector"].astype(np.int64),
        "dch": a["detector_channel"].astype(np.float64),
        "view": a["view"],
        "t": a["time_start"].astype(np.float64),
        "sot": a["samples_over_threshold"].astype(np.float64),
        "w": (a[weight].astype(np.float64)
              if weight and weight.lower() != "none" else None),
    }


def subset(alldata, sl):
    """Return a draw-ready dict (x/y/z/w) for a slice of a load_all() dict."""
    return {
        "x": alldata["x"][sl], "y": alldata["y"][sl], "z": alldata["z"][sl],
        "det": alldata["det"][sl], "dch": alldata["dch"][sl],
        "view": alldata["view"][sl], "t": alldata["t"][sl],
        "sot": alldata["sot"][sl],
        "w": (alldata["w"][sl] if alldata["w"] is not None else None),
    }


def peak_center(data):
    """(z0, x0, y0) of the highest deposit: the TP with the largest weight, or
    (unweighted) the single TP -- used to centre a --peak box on the event."""
    x, y, z, w = data["x"], data["y"], data["z"], data["w"]
    if w is not None and np.isfinite(w).any():
        i = int(np.nanargmax(np.where(np.isfinite(w), w, -np.inf)))
    else:
        g = np.isfinite(x) & np.isfinite(y) & np.isfinite(z)
        if not g.any():
            return None
        # densest 10 cm cell, so a stray TP doesn't drag the box off the event
        xi, yi, zi = x[g], y[g], z[g]
        b = np.floor(np.stack([zi, xi, yi], 1) / 10.0).astype(np.int64)
        _, inv, cnt = np.unique(b, axis=0, return_inverse=True, return_counts=True)
        cell = cnt[inv]
        i = int(np.flatnonzero(g)[np.argmax(cell)])
    return float(z[i]), float(x[i]), float(y[i])


def resolve_limits(data, full_grid=None, zoom_pct=None, peak_cm=None,
                   xlim=None, ylim=None, zlim=None):
    """Compute (xlim, ylim, zlim) for one draw. Explicit limits win, then a
    --peak box around the highest deposit, then a full grid dict
    (geometry.GRIDS entry), then a per-axis zoom percentile, else None
    (auto-scale). Returns the three limits.
    """
    if peak_cm is not None:
        c = peak_center(data)
        if c is not None:
            z0, x0, y0 = c
            h = peak_cm / 2.0
            xlim = xlim or [x0 - h, x0 + h]
            ylim = ylim or [y0 - h, y0 + h]
            zlim = zlim or [z0 - h, z0 + h]
            return xlim, ylim, zlim
    if full_grid is not None:
        xlim = xlim or list(full_grid["x"])
        ylim = ylim or list(full_grid["y"])
        zlim = zlim or list(full_grid["z"])
    elif zoom_pct is not None:
        def pct_range(a):
            a = a[np.isfinite(a)]
            if a.size == 0:
                return None
            lo, hi = np.percentile(a, [zoom_pct, 100 - zoom_pct])
            pad = (hi - lo) * 0.10 or 1.0
            return [float(lo - pad), float(hi + pad)]
        xlim = xlim or pct_range(data["x"])
        ylim = ylim or pct_range(data["y"])
        zlim = zlim or pct_range(data["z"])
    return xlim, ylim, zlim


def _overlay_apa(axzx, axzy, apa):
    """Draw APA boundaries (from geometry.apa_grid_lines) on both panels,
    without disturbing the already-set axis limits. On Z-Y each APA is drawn as
    two boxes: the ACTIVE (sensitive) region solid and the PHYSICAL footprint
    (incl. frame) dashed. On Z-X the z-column edges (active solid, physical
    dashed) are vertical lines, plus the anode plane and the two cathodes."""
    from matplotlib.patches import Rectangle
    act = dict(color="0.35", lw=0.8, ls="-", alpha=0.8, zorder=5)    # active
    phy = dict(color="0.55", lw=0.6, ls="--", alpha=0.7, zorder=4)   # physical

    def uniq_edges(slabs):
        return sorted({round(e, 1) for s in slabs for e in s})

    # Z-X: z-column edges (active + physical), anode plane, cathodes
    for ze in uniq_edges(apa["z_slabs"]):
        axzx.axvline(ze, **act)
    for ze in uniq_edges(apa["z_slabs_phys"]):
        axzx.axvline(ze, **phy)
    axzx.axhline(apa["anode_x"], color="0.25", lw=0.9, ls="-", alpha=0.7, zorder=5)
    for xe in apa["x_range"]:
        axzx.axhline(xe, **act)

    # Z-Y: a box per APA (z-column x y-row), active solid + physical dashed
    def boxes(zslabs, yslabs, style):
        for (z0, z1) in zslabs:
            for (y0, y1) in yslabs:
                axzy.add_patch(Rectangle((z0, y0), z1 - z0, y1 - y0,
                                         fill=False, **style))
    boxes(apa["z_slabs_phys"], apa["y_slabs_phys"], phy)
    boxes(apa["z_slabs"], apa["y_slabs"], act)


def _draw_collection(ax, data, grid, cmap="jet", peak_cm=None):
    """Per-TP collection-plane event display on `ax`. Each X-view TP is drawn as
    a rectangle at its true footprint: one wire wide (WIRE_PITCH_COLLECTION_CM)
    in z, and samples_over_threshold ticks tall (time_start .. time_start+SOT) in
    drift. This is the only cleanly per-TP real-space from this data (particle
    x/y/z is the single true vertex; induction U/V have no per-TP z). Rectangles
    are coloured by weight if present. Returns the PatchCollection (or None)."""
    import geometry as geom
    from matplotlib.collections import PatchCollection
    from matplotlib.patches import Rectangle

    view = np.asarray(data.get("view"))
    if view is None or view.size == 0:
        ax.set_title("collection plane (per TP) -- no TP data")
        return None
    m = (view == "X")
    det = np.asarray(data["det"])[m]
    dch = np.asarray(data["dch"], dtype=float)[m]
    t = np.asarray(data["t"], dtype=float)[m]
    sot = np.asarray(data.get("sot"), dtype=float)[m] if data.get("sot") is not None \
        else np.ones(det.size)
    w = np.asarray(data["w"], dtype=float)[m] if data.get("w") is not None else None
    if det.size == 0:
        ax.set_title("collection plane (per TP) -- no X-view TPs")
        return None

    pitch = geom.WIRE_PITCH_COLLECTION_CM
    zc = geom.collection_z(det, dch, grid)                 # wire centre (cm)
    sign = geom.x_sign_of_detchan(dch)
    d0 = sign * geom.drift_distance_cm(t)                  # drift at time_start
    d1 = sign * geom.drift_distance_cm(t + sot)            # drift at end of pulse
    y_lo = np.minimum(d0, d1)
    height = np.abs(d1 - d0)
    height[height == 0] = pitch                            # guard: 1-sample TPs

    rects = [Rectangle((zc[k] - pitch / 2.0, y_lo[k]), pitch, height[k])
             for k in range(det.size)]
    pc = PatchCollection(rects, cmap=cmap, linewidths=0)
    if w is not None:
        pc.set_array(w)                                   # colour by weight
    else:
        pc.set_facecolor("C0")
    ax.add_collection(pc)

    ax.set_xlabel("z (cm)  [collection wire]")
    ax.set_ylabel("x (cm)  [drift = time_start]")
    title = "collection plane  ({} TPs, true wire x SOT footprint)".format(det.size)
    if peak_cm:
        # crop to a peak_cm x peak_cm box (true cm on BOTH axes: the wire pitch
        # sets how many wires that is, the tick->cm factor how many time ticks)
        # centred on the highest-weight TP, and force equal cm scaling so the
        # box renders as a real square and the TP rectangles show their shape.
        if w is not None and np.isfinite(w).any():
            i = int(np.nanargmax(np.where(np.isfinite(w), w, -np.inf)))
        else:
            i = 0
        cz, cx = zc[i], 0.5 * (d0[i] + d1[i])
        h = peak_cm / 2.0
        ax.set_xlim(cz - h, cz + h)
        ax.set_ylim(cx - h, cx + h)
        ax.set_aspect("equal", adjustable="box")
        nwire = peak_cm / pitch
        ntick = peak_cm / geom.TIME_TICK_CM
        title += "  [{:.0f} cm = {:.0f} wires x {:.0f} ticks]".format(
            peak_cm, nwire, ntick)
    else:
        ax.autoscale_view()
    ax.set_title(title)
    return pc


def draw_realspace(data, bins=400, cmap="jet", logscale=False,
                   weight_label="adc_integral", suptitle=None,
                   xlim=None, ylim=None, zlim=None, fig=None, equal=True,
                   apa=None, collection=False, grid=None, peak_cm=None):
    """Draw Z-X and Z-Y 2D histograms from loaded TP coordinates.

    data : dict with x, y, z, w (as returned by load_tps)
    xlim/ylim/zlim : (lo, hi) cm axis ranges; None auto-scales to the data.
                     Pass the DET_*_RANGE from geometry.py (or --full) to span
                     the whole active volume regardless of where TPs landed.
    fig : reuse this figure (cleared first) instead of making a new one; used
          by the interactive stepper so one window updates in place.
    equal : if True (default), z sets one shared horizontal scale for both
            panels and x & y get the same vertical EXTENT (same cm-per-pixel)
            while each keeps its own centre -- so when zoomed they may cover
            different value ranges but span equal heights. z's scale stays
            independent, keeping the aspect reasonable despite the long z axis.
            False: each axis auto-scales independently.
    apa : a geometry.apa_grid_lines() dict to overlay APA boundaries (z-column
          edges on both panels, the anode plane + cathodes on Z-X, the APA row
          edges on Z-Y). None (default) draws no boundaries.
    collection : if True, add a 3rd panel: the per-TP collection-plane event
          display (each X-view TP at wire->z vs time->drift). Needs grid (a grid
          token) and the per-TP fields (det/dch/view/t) in data. peak_cm, if
          set, crops that panel to a box around its highest-weight TP.
    Returns (fig, (axzx, axzy)).
    """
    x, y, z, w = data["x"], data["y"], data["z"], data["w"]
    good = np.isfinite(x) & np.isfinite(y) & np.isfinite(z)
    x, y, z = x[good], y[good], z[good]
    w = w[good] if w is not None else None

    norm = None
    if logscale:
        from matplotlib.colors import LogNorm
        norm = LogNorm()

    ncols = 3 if collection else 2
    if fig is None:
        fig = plt.figure(figsize=(7.5 * ncols, 6))
    else:
        fig.clf()
    axzx = fig.add_subplot(1, ncols, 1)
    axzy = fig.add_subplot(1, ncols, 2)

    cbl = "sum({})".format(weight_label) if w is not None else "TP count"

    def rng(a, lim):
        if lim:
            return list(lim)
        a = a[np.isfinite(a)]
        return [float(a.min()), float(a.max())] if a.size else None

    zr, xr, yr = rng(z, zlim), rng(x, xlim), rng(y, ylim)
    if equal:
        # z sets a shared horizontal scale for both panels; x and y are put on a
        # common VERTICAL *extent* (same cm-per-pixel), but each keeps its own
        # centre -- so when zoomed in, x and y can sit over different value
        # ranges yet still span the same height. The larger of the two extents
        # wins; the narrower axis is grown symmetrically about its own midpoint.
        verts = [r for r in (xr, yr) if r]
        if verts:
            span = max(r[1] - r[0] for r in verts)

            def recenter(r):
                mid = 0.5 * (r[0] + r[1])
                return [mid - span / 2.0, mid + span / 2.0]

            if xr:
                xr = recenter(xr)
            if yr:
                yr = recenter(yr)

    # hist2d range forces the binning (and thus the axes) to these ranges
    rng_zx = [zr, xr] if (zr and xr) else None
    rng_zy = [zr, yr] if (zr and yr) else None

    h1 = axzx.hist2d(z, x, bins=bins, range=rng_zx, weights=w, cmap=cmap,
                     norm=norm, cmin=(1e-9 if not logscale else None))
    axzx.set_xlabel("z (cm)  [beam]")
    axzx.set_ylabel("x (cm)  [drift]")
    axzx.set_title("Z - X")
    if zr:
        axzx.set_xlim(zr)
    if xr:
        axzx.set_ylim(xr)
    fig.colorbar(h1[3], ax=axzx, label=cbl)

    h2 = axzy.hist2d(z, y, bins=bins, range=rng_zy, weights=w, cmap=cmap,
                     norm=norm, cmin=(1e-9 if not logscale else None))
    axzy.set_xlabel("z (cm)  [beam]")
    axzy.set_ylabel("y (cm)  [vertical]")
    axzy.set_title("Z - Y")
    if zr:
        axzy.set_xlim(zr)
    if yr:
        axzy.set_ylim(yr)
    fig.colorbar(h2[3], ax=axzy, label=cbl)

    if apa is not None:
        _overlay_apa(axzx, axzy, apa)

    if collection:
        axcol = fig.add_subplot(1, ncols, 3)
        sc = _draw_collection(axcol, data, grid, cmap=cmap, peak_cm=peak_cm)
        if sc is not None and data.get("w") is not None:
            fig.colorbar(sc, ax=axcol, label=weight_label)
        if apa is not None:
            # collection panel shares Z-X coords (z beam, x drift): same overlay
            for ze in sorted({round(e, 1) for s in apa["z_slabs"] for e in s}):
                axcol.axvline(ze, color="0.4", lw=0.6, ls="--", alpha=0.7)
            axcol.axhline(0.0, color="0.25", lw=0.9, alpha=0.7)

    if suptitle:
        fig.suptitle(suptitle)
    fig.tight_layout()
    return fig, (axzx, axzy)


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("-i", "--input", default=DEFAULT_FILE, help="ROOT ntuple")
    p.add_argument("--tree", default="tps", help="TTree name (default tps)")
    p.add_argument("--event", type=int, default=None,
                   help="select a single event number (default: all)")
    p.add_argument("--view", choices=["U", "V", "X"], default=None,
                   help="restrict to one plane's TPs (default: all)")
    p.add_argument("--weight", default="adc_integral",
                   help="branch to weight by, or 'none' for TP counts "
                        "(default adc_integral)")
    p.add_argument("--bins", type=int, default=None,
                   help="bins per axis (default 400, or ~0.5 cm cells in "
                        "--peak mode so individual TPs are visible)")
    p.add_argument("--cmap", default="jet")
    p.add_argument("--log", action="store_true", help="log color scale")
    p.add_argument("--full", action="store_true",
                   help="span the whole active volume for this file's grid "
                        "(from geometry.py, detected from the file name), "
                        "instead of auto-scaling to the TPs")
    p.add_argument("--zoom", nargs="?", type=float, const=1.0, default=None,
                   metavar="PCT",
                   help="frame each axis to its [PCT, 100-PCT] percentile so a "
                        "localized event fills the panel, ignoring stray TPs "
                        "(default PCT=1, i.e. 1st-99th; padded 10%%)")
    p.add_argument("--peak", nargs="?", type=float, const=50.0, default=None,
                   metavar="CM",
                   help="crop to a CM x CM box (default 50) centred on the "
                        "highest deposit (max-weight TP, or densest cell if "
                        "unweighted) so a single interaction fills the panels")
    p.add_argument("--xlim", type=float, nargs=2, default=None,
                   metavar=("LO", "HI"), help="x (drift) axis range cm")
    p.add_argument("--ylim", type=float, nargs=2, default=None,
                   metavar=("LO", "HI"), help="y (vertical) axis range cm")
    p.add_argument("--zlim", type=float, nargs=2, default=None,
                   metavar=("LO", "HI"), help="z (beam) axis range cm")
    p.add_argument("--no-equal", dest="equal", action="store_false",
                   help="let each axis auto-scale independently (default: z "
                        "sets a shared horizontal scale, x & y share one "
                        "common vertical scale)")
    p.add_argument("--collection", "--coll", dest="collection",
                   action="store_true",
                   help="add a 3rd panel: per-TP collection-plane event display "
                        "(each X-view TP at wire->z vs time->drift). Only the "
                        "collection view has a clean per-TP position; induction "
                        "U/V are not shown there")
    p.add_argument("--no-apa", dest="apa", action="store_false",
                   help="do not draw APA boundaries (default: draw them, grid "
                        "detected from the file name)")
    p.set_defaults(apa=True)
    p.add_argument("--index", type=int, default=None,
                   help="draw the I-th event in FileMap order (0-based)")
    p.add_argument("--step", action="store_true",
                   help="interactive stepper: load the file once (FileMap) and "
                        "page events with arrow/n/p keys, q to quit")
    p.add_argument("-o", "--out", default=None, help="save image to this path")
    args = p.parse_args()

    if args.input.lower().endswith((".npy", ".npz")):
        p.error(
            "'{}' is a NumPy wire image, not a ROOT TP ntuple.\n"
            "  draw_realspace.py reads the triggerana 'tps' ntuple "
            "(particle_x/y/z).\n"
            "  To draw the wire image (dump_wires.npy) use:  "
            "python draw_wires.py -f {} --panels".format(args.input, args.input))

    # grid detected from the file name, computed once: used by --full (extents)
    # and by the APA-boundary overlay.
    import geometry as geom
    grid = geom.grid_from_filename(args.input) or geom.DEFAULT_GRID
    full_grid = None
    if args.full:
        full_grid = geom.grid_params(args.input)
        print("--full: grid {} extents x={} y={} z={}".format(
            grid, full_grid["x"], full_grid["y"], full_grid["z"]))
    apa_lines = geom.apa_grid_lines(grid) if args.apa else None

    # default binning: 400 across the volume, but ~0.5 cm cells for a --peak
    # crop so each TP shows as a visible cell rather than a sub-pixel speck.
    if args.bins is None:
        args.bins = max(20, int(round(args.peak / 0.5))) if args.peak else 400

    if args.step or args.index is not None:
        step_events(args, full_grid, apa_lines, grid)
        return

    data = load_tps(args.input, tree=args.tree, event=args.event,
                    weight=args.weight, view=args.view)
    bits = ["{} TPs".format(data["x"].size)]
    if args.event is not None:
        bits.append("event {}".format(args.event))
    if args.view is not None:
        bits.append("{} view".format(args.view))
    print("loaded " + ", ".join(bits))

    xlim, ylim, zlim = resolve_limits(
        data, full_grid=full_grid, zoom_pct=args.zoom, peak_cm=args.peak,
        xlim=args.xlim, ylim=args.ylim, zlim=args.zlim)

    fig, _ = draw_realspace(
        data, bins=args.bins, cmap=args.cmap, logscale=args.log,
        weight_label=args.weight, xlim=xlim, ylim=ylim, zlim=zlim,
        equal=args.equal, apa=apa_lines,
        collection=args.collection, grid=grid, peak_cm=args.peak,
        suptitle="real-space TP display  ({})".format(", ".join(bits)))

    if args.out:
        fig.savefig(args.out, dpi=150)
        print("saved", args.out)
    else:
        plt.show()


def step_events(args, full_grid, apa_lines=None, grid=None):
    """FileMap-backed event viewer: load the file once, then draw events by
    index. With --step, page interactively (arrow/n/p keys, q to quit); with
    --index only (and -o), draw that one event and save.
    """
    from filemap import FileMap

    alldata = load_all(args.input, tree=args.tree, weight=args.weight)
    fm = FileMap()
    fm.generate(alldata["run"], alldata["event"])
    events = fm.events()                      # (run, event, lo, hi, n_tp)
    if not events:
        print("no events found")
        return
    print("mapped {} events (run {})".format(
        len(events), sorted(set(e[0] for e in events))))

    # starting index: --index, else the position of --event, else 0
    idx = 0
    if args.index is not None:
        idx = args.index % len(events)
    elif args.event is not None:
        for i, e in enumerate(events):
            if e[1] == args.event:
                idx = i
                break

    def draw(i, fig=None):
        run, ev, lo, hi, ntp = events[i]
        data = subset(alldata, slice(lo, hi + 1))
        xlim, ylim, zlim = resolve_limits(
            data, full_grid=full_grid, zoom_pct=args.zoom, peak_cm=args.peak,
            xlim=args.xlim, ylim=args.ylim, zlim=args.zlim)
        title = ("real-space TP display  (event {} of {}: run {} ev {}, {} TPs)"
                 .format(i, len(events) - 1, run, ev, ntp))
        return draw_realspace(
            data, bins=args.bins, cmap=args.cmap, logscale=args.log,
            weight_label=args.weight, xlim=xlim, ylim=ylim, zlim=zlim,
            equal=args.equal, apa=apa_lines,
            collection=args.collection, grid=grid, peak_cm=args.peak,
            suptitle=title, fig=fig)[0]

    # one-shot: --index with an output file (no interactive window)
    if not args.step and args.out:
        fig = draw(idx)
        fig.savefig(args.out, dpi=150)
        print("saved event index {} (run {} ev {}) -> {}".format(
            idx, events[idx][0], events[idx][1], args.out))
        return

    # interactive stepper
    state = {"i": idx}
    fig = draw(state["i"])

    def on_key(event):
        if event.key in ("right", "n", " "):
            state["i"] = (state["i"] + 1) % len(events)
        elif event.key in ("left", "p"):
            state["i"] = (state["i"] - 1) % len(events)
        elif event.key in ("q", "escape"):
            plt.close(fig)
            return
        else:
            return
        draw(state["i"], fig=fig)
        fig.canvas.draw_idle()

    fig.canvas.mpl_connect("key_press_event", on_key)
    print("stepper: n/right=next, p/left=prev, q=quit  "
          "(starting at index {})".format(idx))
    if args.out:
        fig.savefig(args.out, dpi=150)
        print("saved starting event -> {}".format(args.out))
    plt.show()


if __name__ == "__main__":
    main()
