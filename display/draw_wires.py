#!/usr/bin/env python
# modified using Claude Code with claude-opus-4-8 by H. Schellman on 2026-12-18 at 20:42 UTC
# modified using Claude Code with claude-opus-4-8 by H. Schellman on 2026-12-18 at 22:57 UTC
# modified using Claude Code with claude-opus-4-8 by H. Schellman on 2026-12-19 at 01:26 UTC
# modified using Claude Code with claude-opus-4-8 by H. Schellman on 2026-12-19 at 01:40 UTC
# modified using Claude Code with claude-opus-4-8 by H. Schellman on 2026-12-19 at 17:52 UTC
# modified using Claude Code with claude-opus-4-8 by H. Schellman on 2026-12-19 at 18:00 UTC
# modified using Claude Code with claude-opus-4-8 by H. Schellman on 2026-12-19 at 21:22 UTC
# modified using Claude Code with claude-opus-4-8 by H. Schellman on 2026-12-19 at 21:42 UTC
# modified using Claude Code with claude-opus-4-8 by H. Schellman on 2026-12-19 at 23:41 UTC
# modified using Claude Code with claude-opus-4-8 by H. Schellman on 2026-12-20 at 00:36 UTC
# modified using Claude Code with claude-opus-4-8 by H. Schellman on 2026-12-20 at 15:56 UTC
# modified using Claude Code with claude-opus-4-8 by H. Schellman on 2026-12-20 at 20:52 UTC
# modified using Claude Code with claude-opus-4-8 by H. Schellman on 2026-12-20 at 20:57 UTC
# modified using Claude Code with claude-opus-4-8 by H. Schellman on 2026-12-20 at 21:08 UTC
# modified using Claude Code with claude-opus-4-8 by H. Schellman on 2026-12-20 at 21:05 UTC
# modified using Claude Code with claude-opus-4-8 by H. Schellman on 2026-12-20 at 21:10 UTC
# modified using Claude Code with claude-opus-4-8 by H. Schellman on 2026-12-20 at 21:14 UTC
"""
Draw a dumped wire-signal array (channels x ticks) as a 2D image.

The input is the .npy produced by scripts/dump_wires.py, which stores the
per-channel gauss-deconvolved Wire signals sorted by channel number, i.e. an
array of shape (n_channels, n_ticks) of float32 charge values. This is the
stage downstream of the HDF5 / art-ROOT file, already reshaped into an image,
so it can be shown directly without the flat->2D reshape that evd3apa.py does.

Channel layout (DUNE 10kt APA, verified against the triggerana ntuple's
channel/detector/view branches): 2560 channels per APA, in three planes
    U (induction)  : detector_channel    0 .. 800
    V (induction)  : detector_channel  800 .. 1600
    X (collection) : detector_channel 1600 .. 2560
with global channel = detector*2560 + detector_channel, so APA (detector) =
channel // 2560. The full array holds N_APA = n_channels // 2560 APAs laid end
to end. draw_apa_panels() shows these as a grid of one row per APA and one
column per view (U/V/X). Note the collection plane is labeled 'X' (not 'Z') in
this sample's convention.
"""

import argparse
import os
import sys
import numpy as np
import matplotlib as mpl
import matplotlib.pyplot as plt
from matplotlib.colors import LinearSegmentedColormap
from mpl_toolkits.axes_grid1 import make_axes_locatable

# Custom sequential colormap "blueorange": 0 reads blue (empty channels), ramping
# up through light tones to orange at the top (instead of yellow). Registered by
# name so --cmap blueorange / jet / cividis all work as plain strings.
_BLUEORANGE = LinearSegmentedColormap.from_list("blueorange", [
    "#08224a",   # 0.0  dark blue  (zero / empty)
    "#2e6db4",   # blue
    "#7fb0d6",   # light blue
    "#f2b36a",   # light orange
    "#e8700a",   # 1.0  orange     (hottest)
])

# MicroBooNE / TITUS default event-display palette (navy -> cyan -> green ->
# yellow -> red). 0 reads deep navy, so empty channels still show blue.
_MICROBOONE = LinearSegmentedColormap.from_list("microboone", [
    (0.00, "#000080"),   # deep navy  (baseline / zero)
    (0.25, "#00AAFF"),   # cyan
    (0.50, "#00FF00"),   # green
    (0.75, "#FFFF00"),   # yellow
    (1.00, "#FF0000"),   # red        (peak charge)
])
for _cm, _name in ((_BLUEORANGE, "blueorange"), (_MICROBOONE, "microboone")):
    try:
        mpl.colormaps.register(_cm, name=_name)
    except (ValueError, AttributeError):
        pass   # already registered, or very old matplotlib

def _warn_import(modname, exc):
    """Announce a failed optional import on stderr so a missing or broken
    module is visible instead of being silently skipped. Distinguishes the
    module file simply not being on sys.path (a broken install) from a module
    that is present but fails to import (a missing sub-dependency or a bug in
    it) -- the latter is usually the more important thing to know about."""
    if isinstance(exc, ModuleNotFoundError) and getattr(exc, "name", None) == modname:
        print("warning: optional module '{}' not found on sys.path -- "
              "its features are disabled".format(modname), file=sys.stderr)
    else:
        print("warning: optional module '{}' present but failed to import "
              "({}: {}) -- its features are disabled".format(
                  modname, type(exc).__name__, exc), file=sys.stderr)


# DUNE APA channel layout (2560 channels/APA, 3 planes). Single source of
# truth is geometry.py (calibrated from the triggerana ntuple); fall back to a
# local copy if that module can't be imported.
try:
    import geometry as geom
    from geometry import CHANS_PER_APA, APA_VIEWS
    _HAVE_GEOM = True
except ImportError as _e:
    _warn_import("geometry", _e)
    geom = None
    _HAVE_GEOM = False
    CHANS_PER_APA = 2560
    APA_VIEWS = {
        "U": (0, 800),      # induction
        "V": (800, 1600),   # induction
        "X": (1600, 2560),  # collection (labeled 'X', not 'Z', in this data)
    }

# readh5.py is the event reader: the Event container opens the .npy/.h5(.gz) and
# serves the wire array, run/event, and reco tracks (present in data as well as
# MC). truth.py interprets the MC generator/largeant groups the Event hands it.
try:
    import readh5
    _HAVE_READH5 = True
except ImportError as _e:
    _warn_import("readh5", _e)
    readh5 = None
    _HAVE_READH5 = False

# truth.py turns the generator group into particle dicts / the table; optional
try:
    import truth as truthmod
    _HAVE_TRUTH = True
except ImportError as _e:
    _warn_import("truth", _e)
    truthmod = None
    _HAVE_TRUTH = False

# how to combine pixels when rebinning (see --rebin)
REDUCERS = {"sum": np.sum, "mean": np.mean, "max": np.max}


def _log_norm_cmap(cmap, vmin, vmax):
    """Build a (LogNorm, cmap) pair for a log heat scale with 0 protection.

    The log floor is vmin if it is positive, else 1.0; values at/below the floor
    (0 and negative deconvolution artefacts) clip to the bottom colour, and the
    colormap's under/bad colours are set to that same bottom (blue) so empty
    pixels still read as 0. vmax=None lets matplotlib autoscale the top.
    """
    from matplotlib.colors import LogNorm
    floor = vmin if (vmin is not None and vmin > 0) else 1.0
    norm = LogNorm(vmin=floor, vmax=vmax, clip=True)
    cm = mpl.colormaps[cmap] if isinstance(cmap, str) else cmap
    cm = cm.copy()
    cm.set_under(cm(0.0))
    cm.set_bad(cm(0.0))
    return norm, cm, floor


def _pixel_tag(pixelsize, reduce):
    """Short label describing the rebinning, '' when none is applied."""
    if pixelsize and pixelsize > 1:
        return "  [{0}x{0} {1}]".format(pixelsize, reduce)
    return ""


def _label_vmax_tick(cb, vmax, logscale):
    """On a LOG colorbar, add a labelled tick at vmax when vmax is not a power of
    10. The auto log ticks only mark decades (10^0, 10^1, ...), so a scale top like
    40 or 500 is otherwise unnumbered; this puts the actual maximum on the bar.
    Keeps the existing decade ticks below vmax. No-op for linear scales or when
    vmax is already a power of 10."""
    if not logscale or not vmax or vmax <= 0:
        return
    lg = np.log10(vmax)
    if abs(lg - round(lg)) < 1e-6:
        return                                   # already a power of 10 -> labelled
    # decade ticks strictly inside the colorbar's own [vmin, vmax] range (using a
    # tick below vmin would stretch the bar into blank/unmapped space), then vmax.
    lo = float(cb.norm.vmin) if (cb.norm.vmin and cb.norm.vmin > 0) else 1.0
    k0, k1 = int(np.ceil(np.log10(lo))), int(np.floor(np.log10(vmax)))
    ks = [k for k in range(k0, k1 + 1) if 10.0 ** k < vmax]
    ticks = [10.0 ** k for k in ks] + [float(vmax)]
    labels = [r"$10^{%d}$" % k for k in ks] + ["%g" % vmax]   # 40.0->'40', 7.5->'7.5'
    cb.set_ticks(ticks)
    cb.set_ticklabels(labels)


def rebin2d(a, n, func=np.sum):
    """Combine n x n blocks of a 2D array into single pixels.

    Trims any leftover rows/columns that don't fill a full n x n block.
    Returns a with shape (rows//n, cols//n); n<=1 returns a unchanged.
    `func` reduces each block (default np.sum; use np.mean, np.max, ...).
    """
    if n is None or n <= 1:
        return a
    r, c = a.shape
    r2, c2 = (r // n) * n, (c // n) * n
    if r2 == 0 or c2 == 0:
        return a
    a = a[:r2, :c2]
    return func(a.reshape(r2 // n, n, c2 // n, n), axis=(1, 3))


def _peak_index(sub, win_rows=1, win_cols=1):
    """Locate the peak REGION of a (already-rebinned) block, robust to one hot cell.

    Now that --tiled draws at single-pixel resolution, a lone noisy/hot pixel can
    hijack a plain argmax and drag the --peak crop box onto nothing. Instead smooth
    `sub` with a win_rows x win_cols box-average and take the argmax of THAT, so the
    box centres on the brightest sustained cluster rather than a spike. The window
    is rectangular because a pixel is not square in cm: wire pitch (~0.48 cm) and a
    time tick (~0.08 cm) differ, so the caller passes DIFFERENT pixel counts per
    axis to cover the same physical size (see --peak-window, in cm). Returns
    (iw, it, val): the window-centre indices and the local window-mean charge there
    (the mean, so cross-block comparisons stay on the same footing). A 1 x 1 window
    falls back to the raw single-pixel argmax.
    """
    sub = np.asarray(sub, dtype=float)
    if sub.size == 0:
        return None
    win_rows = max(1, int(win_rows))
    win_cols = max(1, int(win_cols))
    if win_rows <= 1 and win_cols <= 1:
        iw, it = np.unravel_index(int(np.argmax(sub)), sub.shape)
        return iw, it, float(sub[iw, it])
    nrow, ncol = sub.shape
    # integral (summed-area) image, zero-padded, for O(1) box sums at every cell
    sat = np.zeros((nrow + 1, ncol + 1), dtype=float)
    sat[1:, 1:] = np.cumsum(np.cumsum(sub, axis=0), axis=1)
    hr, hc = win_rows // 2, win_cols // 2
    r, c = np.arange(nrow), np.arange(ncol)
    r0 = np.clip(r - hr, 0, nrow)[:, None]
    r1 = np.clip(r + hr + 1, 0, nrow)[:, None]
    c0 = np.clip(c - hc, 0, ncol)[None, :]
    c1 = np.clip(c + hc + 1, 0, ncol)[None, :]
    total = sat[r1, c1] - sat[r0, c1] - sat[r1, c0] + sat[r0, c0]
    mean = total / ((r1 - r0) * (c1 - c0))     # clamped window, so edges stay fair
    iw, it = np.unravel_index(int(np.argmax(mean)), mean.shape)
    return iw, it, float(mean[iw, it])


def _clamp_window(center, half, lo, hi):
    """Centre a 2*half-wide window on `center`, but slide it so it stays fully inside
    the detector extent [lo, hi] -- so a --peak crop near an edge sits flush against
    it instead of showing blank space past the detector. If the window is wider than
    the extent, return the whole extent. Returns (a, b) with a < b."""
    if hi < lo:
        lo, hi = hi, lo
    width = 2.0 * half
    if width >= (hi - lo):
        return lo, hi
    a, b = center - half, center + half
    if a < lo:
        a, b = lo, lo + width            # scootch right off the low edge
    elif b > hi:
        a, b = hi - width, hi            # scootch left off the high edge
    return a, b


def _draw_vertex_marker(ax, z, x, style):
    """Mark a truth vertex at (z, x) on ax with `style`: 'circle' (default; a faint
    open ring ~20 px across, centre clear so the start stays visible), 'plus' (a
    small semi-transparent +, flags the spot but lets the charge under it show), or
    'none'."""
    if style == "none":
        return
    if style == "circle":
        ax.plot(z, x, marker="o", mfc="none", mec="white",
                ms=14, mew=0.8, alpha=0.3, zorder=10, linestyle="None")
    else:                                              # 'plus' (default)
        ax.plot(z, x, marker="+", color="white", ms=1.75, mew=0.5, zorder=10,
                alpha=0.5)


def _peak_win_pixels(peak_win_cm, pixelsize, pitch, tick_cm):
    """Convert a physical --peak-window size (cm) into per-axis pixel counts for a
    rebinned block: wires along axis 0 (pitch cm each), ticks along axis 1 (tick_cm
    each), both already scaled by pixelsize. <=0 cm -> (1, 1) = single-pixel argmax."""
    if peak_win_cm is None or peak_win_cm <= 0:
        return 1, 1
    win_r = max(1, int(round(peak_win_cm / (pixelsize * pitch))))
    win_c = max(1, int(round(peak_win_cm / (pixelsize * tick_cm))))
    return win_r, win_c


def draw_wires(data, c0=0, c1=None, t0=0, t1=None,
               vmin=-2.5, vmax=10.0, cmap='jet', ax=None, title=None,
               pixelsize=1, reduce='sum', logscale=False):
    """Draw a (channel x tick) array as a 2D event-display image.

    Parameters
    ----------
    data : 2D array or path to a .npy file, shape (n_channels, n_ticks)
    c0, c1 : channel window [c0, c1); c1=None means all channels
    t0, t1 : tick window [t0, t1); t1=None means all ticks
    vmin, vmax : color scale limits (ke per pixel); None autoscales that end
                 to the displayed data (ROOT-style)
    cmap : matplotlib colormap name
    ax : existing Axes to draw into; a new figure is made if None
    title : plot title; a default is built if None
    pixelsize : combine pixelsize x pixelsize (channel x tick) blocks into one
                pixel (1 = no rebinning)
    reduce : how to combine each block, one of 'sum' (default), 'mean', 'max'

    Returns
    -------
    (fig, ax, im) : the figure, axes, and AxesImage.
    """
    if isinstance(data, str):
        data = np.load(data, mmap_mode='r')
    nchan, nticks = data.shape

    c1 = nchan if c1 is None else c1
    t1 = nticks if t1 is None else t1

    # materialise just the requested window (handles mmap too)
    sub = np.asarray(data[c0:c1, t0:t1])
    sub = rebin2d(sub, pixelsize, REDUCERS[reduce])
    # trimmed extent after rebinning (keeps axes in channel/tick coordinates)
    ce1 = c0 + sub.shape[0] * pixelsize
    te1 = t0 + sub.shape[1] * pixelsize

    # autoscale either end that was left as None (ROOT-style z-axis)
    if vmin is None:
        vmin = float(sub.min()) if sub.size else 0.0
    if vmax is None:
        vmax = float(sub.max()) if sub.size else 1.0

    # channels on x, ticks on y increasing upward (matches evd3apa.py)
    z = np.flip(sub.transpose(), 0)

    if ax is None:
        fig, ax = plt.subplots(figsize=(12, 8))
    else:
        fig = ax.figure

    if logscale:
        norm, dcmap, _ = _log_norm_cmap(cmap, vmin, vmax)
        im = ax.imshow(z, extent=[c0, ce1, t0, te1], aspect='auto',
                       interpolation='nearest', norm=norm, cmap=dcmap, rasterized=True)
    else:
        im = ax.imshow(z, extent=[c0, ce1, t0, te1], aspect='auto',
                       interpolation='nearest', vmin=vmin, vmax=vmax, cmap=cmap, rasterized=True)

    divider = make_axes_locatable(ax)
    cax = divider.append_axes("right", "3%", pad="2%")
    cb = fig.colorbar(im, cax=cax)
    cb.set_label("Charge/tick/channel (ke)")

    ax.set_xlabel("Channel")
    ax.set_ylabel("Ticks (0.5 $\\mu$s)")
    if title is None:
        title = "wire signals  channels {}:{}  ticks {}:{}{}".format(
            c0, c1, t0, t1, _pixel_tag(pixelsize, reduce))
    ax.set_title(title)
    return fig, ax, im


def active_apas(data, chans_per_apa=CHANS_PER_APA):
    """Return the list of APA indices that carry any nonzero signal."""
    a = np.asarray(data)
    napa = a.shape[0] // chans_per_apa
    out = []
    for ap in range(napa):
        block = a[ap * chans_per_apa:(ap + 1) * chans_per_apa]
        if np.count_nonzero(block):
            out.append(ap)
    return out


def draw_apa_panels(data, apas=None, views=("U", "V", "X"),
                    t0=0, t1=None, vmin=-2.5, vmax=10.0, cmap='jet',
                    chans_per_apa=CHANS_PER_APA, only_active=True,
                    suptitle=None, pixelsize=1, reduce='sum', real=False,
                    grid="1x2x6", logscale=False, run_event=None):
    """Draw the wire array as a grid of panels: one row per APA, one column
    per view (U/V/X).

    Parameters
    ----------
    data : 2D array or path to a .npy file, shape (n_channels, n_ticks)
    apas : iterable of APA indices to show; None means all (or, with
           only_active, just the APAs that contain signal)
    views : which planes to show, any subset/order of ("U", "V", "X")
    t0, t1 : tick window shared by every panel
    vmin, vmax : shared color scale; None autoscales that end to the whole
                 displayed grid (ROOT-style, one scale for every panel)
    cmap : colormap name
    only_active : if apas is None, restrict to APAs with nonzero signal
    suptitle : overall figure title
    pixelsize : combine pixelsize x pixelsize (channel x tick) blocks into one
                pixel (1 = no rebinning)
    reduce : how to combine each block, one of 'sum' (default), 'mean', 'max'
    real : label axes in real coordinates (cm) via geometry.py -- tick -> drift
           on y; for collection (X) the x axis is the in-plane beam position
           (wire index * collection pitch); induction wire positions are not
           solved, so U/V keep wire index. APPROXIMATE (nominal constants).
    grid : detector grid token ('1x2x6' or '1x2x2'); sets the real-space APA
           centres used by --real. It is NOT in the .npy file name, so pass it
           explicitly (the number of APAs still comes from the array shape).

    Returns
    -------
    (fig, axes) : the figure and a 2D array of Axes (n_apa x n_view).
    """
    if real and not _HAVE_GEOM:
        raise RuntimeError("--real needs geometry.py (not importable)")
    z_centers, y_centers = (geom.apa_centers(grid) if (real and _HAVE_GEOM)
                            else (None, None))
    if isinstance(data, str):
        data = np.load(data, mmap_mode='r')
    nchan, nticks = data.shape
    t1 = nticks if t1 is None else t1

    if apas is None:
        apas = active_apas(data, chans_per_apa) if only_active \
            else list(range(nchan // chans_per_apa))
    apas = list(apas)
    if not apas:
        raise ValueError("no APAs to draw (no signal found?)")

    nrow, ncol = len(apas), len(views)
    # floor the width so row labels / suptitle are not clipped for 1-2 columns
    fig_w = max(6.0, 3.6 * ncol)
    fig, axes = plt.subplots(nrow, ncol, squeeze=False,
                             sharey=True,
                             figsize=(fig_w, 2.4 * nrow))

    # first pass: rebin every panel's data so a None vmin/vmax can autoscale
    # to one shared range across the whole grid (like a single ROOT z-axis)
    blocks = {}
    for r, ap in enumerate(apas):
        base = ap * chans_per_apa
        for c, view in enumerate(views):
            lo, hi = APA_VIEWS[view]
            ch0, ch1 = base + lo, base + hi
            sub = rebin2d(np.asarray(data[ch0:ch1, t0:t1]),
                          pixelsize, REDUCERS[reduce])
            blocks[(r, c)] = (sub, hi - lo)
    allvals = np.concatenate([b[0].ravel() for b in blocks.values()
                              if b[0].size]) if blocks else np.array([0.0])
    if vmin is None:
        vmin = float(allvals.min())
    if vmax is None:
        vmax = float(allvals.max())

    # interpolation='nearest' => no antialiased resampling, so a screen pixel
    # shows an actual data sample instead of a blend of its neighbours (keeps
    # sparse single-tick TP hits from being dimmed away, esp. under --log).
    if logscale:
        norm, draw_cmap, _ = _log_norm_cmap(cmap, vmin, vmax)
        imkw = dict(norm=norm, cmap=draw_cmap, interpolation="nearest", rasterized=True)
    else:
        imkw = dict(vmin=vmin, vmax=vmax, cmap=cmap, interpolation="nearest", rasterized=True)

    im = None
    for r, ap in enumerate(apas):
        for c, view in enumerate(views):
            sub, _ = blocks[(r, c)]
            we1 = sub.shape[0] * pixelsize           # wires-in-plane extent
            te1 = t0 + sub.shape[1] * pixelsize      # tick extent
            lo = APA_VIEWS[view][0]
            z = np.flip(sub.transpose(), 0)  # ticks up, channels across
            ax = axes[r][c]

            if real:
                # y: tick -> drift cm; x: collection wire -> in-plane beam (z)
                # position cm (wire index * collection pitch). Induction wire
                # positions are not solved, so U/V keep wire index.
                ylo, yhi = geom.drift_distance_cm(t0), geom.drift_distance_cm(te1)
                if view == "X":
                    xlo, xhi = 0.0, we1 * geom.WIRE_PITCH_COLLECTION_CM
                else:
                    xlo, xhi = 0, we1  # induction wire index (cm not solved)
                extent = [xlo, xhi, ylo, yhi]
            else:
                extent = [0, we1, t0, te1]

            im = ax.imshow(z, extent=extent, aspect='auto', **imkw)
            if r == 0:
                ax.set_title("{} view".format(view))
            if c == 0:
                if real:
                    zc, yc = geom.apa_rowcol(ap)
                    ax.set_ylabel("APA {} (z={:.0f},y={:.0f})\ndrift (cm)".format(
                        ap, z_centers[zc], y_centers[yc]))
                else:
                    ax.set_ylabel("APA {}\nTicks (0.5 $\\mu$s)".format(ap))
            if r == nrow - 1:
                if real:
                    ax.set_xlabel("beam z (cm)" if view == "X" else "wire (U/V)")
                else:
                    ax.set_xlabel("Wire in plane")

    # Assemble the figure title first so the top margin can be sized to its line
    # count (base line + optional run/event line).
    suptitle = (suptitle or "") + _pixel_tag(pixelsize, reduce)
    re_label = _run_event_label(run_event)
    if re_label:
        # second title line so the run/event rides along with the panels grid
        suptitle = (suptitle.rstrip() + "\n" + re_label) if suptitle.strip() \
            else re_label
    n_sup = (suptitle.count("\n") + 1) if suptitle.strip() else 0

    # Reserve the TOP margin in absolute inches (not a fixed fraction): the column
    # titles ("U view"...) sit just above the axes and the suptitle sits above
    # those, so a fixed fraction shrinks to nothing for short (few-APA) figures and
    # the run/event line lands on top of the "V view" label. Figure height is
    # 2.4 in per APA row (see figsize above).
    fig_h = 2.4 * nrow
    col_title_in = 0.34               # headroom above the axes for the "<view> view" titles
    gap_in = 0.14                     # gap between those titles and the suptitle
    sup_in = 0.24 * n_sup             # suptitle text (~0.24 in per line)
    top_in = col_title_in + gap_in + sup_in + 0.12   # + small pad at the very top
    top = 1.0 - top_in / fig_h

    # reserve side margins as absolute inches so labels/title fit at any width, and
    # add one shared colorbar spanning the plot band for the whole grid
    left = 0.9 / fig_w
    right = 1.0 - 0.85 / fig_w
    fig.subplots_adjust(left=left, right=right, top=top, bottom=0.07,
                        wspace=0.1, hspace=0.25)
    cax = fig.add_axes([right + 0.02, 0.10, 0.012 * 6.0 / fig_w, max(0.1, top - 0.10)])
    cb = fig.colorbar(im, cax=cax)
    cb.set_label("Charge/tick/channel (ke)")

    if suptitle.strip():
        # Anchor the title a fixed inch-distance above the axes band with
        # va="bottom" so extra lines grow UPWARD into the pad and never drop onto
        # the column titles, whatever the row count.
        y_sup = top + (col_title_in + gap_in) / fig_h
        fig.suptitle(suptitle, y=y_sup, va="bottom")
    return fig, axes


def _run_event_label(run_event):
    """One-line 'run R  evt E' from a run_event dict (either half dropped if
    absent), or '' if there is nothing to show."""
    if not run_event:
        return ""
    bits = []
    if run_event.get("run") is not None:
        bits.append("run {}".format(run_event["run"]))
    if run_event.get("event") is not None:
        bits.append("evt {}".format(run_event["event"]))
    return "  ".join(bits)


def _overlay_tracks(tracks, ax_for):
    """Overlay reco tracks as thin white polylines, returning the number drawn.

    tracks is a list of (M,3) (x,y,z cm) point arrays (readh5.Event.tracks), one
    per reco track. An array may contain NaN rows (a jump inside the track): plot
    draws a gap there, and nanmean/nanmin ignore them for routing. ax_for(mean_y)
    picks the Axes a track is drawn on -- for the multi-strip FD view this is the
    strip nearest the track's mean y; for a single-panel view it just returns that
    panel; None skips the track. The collection view is (beam z, drift x), so a
    track is plotted as (z, x) = (col2, col0). A high zorder keeps the line above
    the hit image (call this AFTER drawing hits)."""
    n = 0
    for seg in (tracks or []):
        seg = np.asarray(seg, dtype=float)
        if seg.ndim != 2 or seg.shape[1] < 3:
            continue
        finite = seg[np.isfinite(seg[:, 1])]
        if finite.shape[0] < 2:                 # need >=2 real points to draw
            continue
        ax = ax_for(float(np.nanmean(seg[:, 1])))
        if ax is None:
            continue
        ax.plot(seg[:, 2], seg[:, 0], color="white", lw=0.5, alpha=0.9,
                solid_capstyle="round", zorder=11)
        n += 1
    return n


def _draw_truth_table(fig, box, parts, run_event=None, vertex=None, gen_name=None):
    """Render a right-side truth panel inside `box` = (x0, x1, y0, y1) in figure
    fractions: a small header (run/event, interaction vertex) then one row per
    generator particle giving its name and kinetic energy T = E - m in MeV.

    Particle names use the matplotlib-mathtext forms (pdg_tex, e.g. $\\pi^0$),
    which are not monospace, so each column is drawn as TWO aligned pieces -- the
    names left-aligned, the momenta right-aligned at a fixed x -- instead of one
    space-padded block, so the numbers still line up. Laid out in as many columns
    as needed (1-3) so even a busy neutrino final state (tens of particles) fits
    the panel height at a legible size. Returns nothing; draws on the figure."""
    x0, x1, y0, y1 = box
    # (left, right) pairs: left = name (mathtext) / header label, right = value.
    # Header lines keep right empty so only the particle rows carry a number.
    head = []
    if gen_name:
        # which generator group the truth came from ('generator', or 'marley' for
        # the supernova signal in prodmarley SNB files)
        head.append(("generator: {}".format(gen_name), ""))
    if run_event:
        # DUNE doesn't really use subrun, so only run + event are shown (any
        # parsed subrun is kept in the dict but not displayed).
        if run_event.get("run") is not None:
            head.append(("run {}".format(run_event["run"]), ""))
        if run_event.get("event") is not None:
            head.append(("evt {}".format(run_event["event"]), ""))
    if vertex is not None:
        head.append(("vertex (cm):", ""))
        head.append((" x={:+.1f}".format(vertex[0]), ""))
        head.append((" y={:+.1f}".format(vertex[1]), ""))
        head.append((" z={:+.1f}".format(vertex[2]), ""))
    # incoming beam in its own little block, kept apart from the final state:
    # the beam neutrino and the (at-rest) target nucleus.
    init = [q for q in parts if q.get("role") == "initial"]
    if init:
        head.append(("", ""))
        head.append(("incoming:", ""))
        for q in init:
            head.append((" " + q.get("tex", q["name"]),
                         "{:.0f}".format(q["T"] * 1000.0)))
    head.append(("", ""))
    head.append(("particle", "T[MeV]"))
    head.append(("─" * 8, "─" * 6))
    # final-state particles (what Geant4 tracks out of the nucleus) are plain;
    # any intermediate particles that are listed (only with --show_int) are shown
    # in parentheses -- these decayed or were absorbed inside the nucleus.
    rows = []
    for q in parts:
        role = q.get("role")
        if role == "initial":
            continue                              # already in the header block
        nm = q.get("tex", q["name"])
        tv = "{:.1f}".format(q["T"] * 1000.0)
        paren = (role == "intermediate") if role else (not q.get("stable", True))
        if paren:
            nm, tv = "(" + nm + ")", "(" + tv + ")"
        rows.append((nm, tv))

    fig_w, fig_h = fig.get_figwidth(), fig.get_figheight()
    avail_h = (y1 - y0) * fig_h          # inches
    avail_w = (x1 - x0) * fig_w          # inches

    # choose column count (1..3) + font so header+rows fit the panel
    ncol, fpt = 1, 5.0
    for nc in (1, 2, 3):
        per = -(-len(rows) // nc)                 # rows per column (ceil)
        col0_lines = len(head) + per              # header lives in column 0
        max_lines = max(col0_lines, per)
        fpt_h = avail_h * 72.0 / (1.3 * max(max_lines, 1))     # fit by height
        fpt_w = (avail_w / nc) * 72.0 / (0.62 * 17.5)          # fit 17-char cols
        cand = min(fpt_h, fpt_w, 9.0)
        if cand >= 5.0 or nc == 3:
            ncol, fpt = nc, max(cand, 3.8)
            break

    per = -(-len(rows) // ncol)
    # pack columns left with a small gap (one column is ~17 monospace chars
    # wide) rather than spreading them evenly across the whole panel; the number
    # column is right-aligned ~15.5 chars in, leaving a gap before the next one.
    char_in = 0.62 * fpt / 72.0
    step = min((char_in * 17.5 + 0.12) / fig_w, (x1 - x0) / ncol)
    val_off = char_in * 15.5 / fig_w
    for c in range(ncol):
        pairs = (list(head) if c == 0 else []) + rows[c * per:(c + 1) * per]
        col_x = x0 + c * step
        tkw = dict(va="top", family="monospace", fontsize=fpt,
                   linespacing=1.3, color="0.1")
        fig.text(col_x, y1, "\n".join(L for L, _ in pairs), ha="left", **tkw)
        fig.text(col_x + val_off, y1, "\n".join(R for _, R in pairs),
                 ha="right", **tkw)


def _draw_tiled_pdhd(data, t0=0, t1=None, vmin=-2.5, vmax=10.0, cmap='jet',
                     pixelsize=1, reduce='sum', only_active=True, apas=None,
                     suptitle=None, peak_cm=None, logscale=False,
                     apa_labels=True, run_event=None, tracks=None, peak_win_cm=5.0):
    """ProtoDUNE-HD (NP04) collection-plane real-space view.

    ONE panel: beam z (0..460 cm) on the horizontal, drift x on the vertical with
    the central CATHODE at x=0 and the two anode walls at x=+-360 cm. Each of the 4
    APAs draws its two collection faces fanning out from its wall: one toward the
    cathode (real) and one away, into the wall (ghost, |x|>360). The default +-720
    cm view shows both faces (for checking the mapping); crop later to +-400 to drop
    the ghosts. Collection (X) only, like the FD draw_tiled. Returns (fig, ax).
    Geometry (placement, walls, view limits) comes from geometry.py so this stays a
    pure drawing routine; it reuses draw_tiled's rebin / colour / peak machinery."""
    if isinstance(data, str):
        data = np.load(data, mmap_mode='r')
    nchan, nticks = data.shape
    t1 = nticks if t1 is None else t1
    n_apa = nchan // CHANS_PER_APA
    pitch, tick_cm = geom.WIRE_PITCH_COLLECTION_CM, geom.TIME_TICK_CM
    half = geom.APA_ACTIVE_LENGTH_CM / 2.0
    frame = geom.tiled_frame("pdhd", None, n_apa)

    def coll_active(ap):
        base = ap * CHANS_PER_APA
        return bool(np.count_nonzero(
            np.asarray(data[base + 1600:base + CHANS_PER_APA])))

    if apas is not None:
        apas = list(apas)
    elif only_active:
        apas = [ap for ap in range(n_apa) if coll_active(ap)]
        if not apas:
            raise ValueError("no APAs with collection signal to draw")
    else:
        apas = list(range(n_apa))

    # face A = det_chan 1600..2079 (sign -1), face B = 2080..2559 (sign +1):
    # x = x_wall + sign * drift  (the SAME per-face split the FD uses, X_CH_MID=2080)
    faces = [("A", 1600, 2080, -1), ("B", 2080, 2560, +1)]

    # rebin each face block; track the peak REGION's real (z, x) for --peak. The
    # peak window is peak_win_cm in BOTH directions, i.e. the same physical size, so
    # it is a different pixel count along wires vs ticks (pitch != tick_cm).
    win_r, win_c = _peak_win_pixels(peak_win_cm, pixelsize, pitch, tick_cm)
    blocks = {}
    peak = {"val": -np.inf, "z": None, "x": None}
    for ap in apas:
        base = ap * CHANS_PER_APA
        pl = geom.tiled_placement("pdhd", None, ap)
        for fname, lo, hi, sgn in faces:
            sub = rebin2d(np.asarray(data[base + lo:base + hi, t0:t1]),
                          pixelsize, REDUCERS[reduce])
            blocks[(ap, fname)] = sub
            pk = _peak_index(sub, win_r, win_c)
            if pk is not None:
                iw, it, v = pk
                if v > peak["val"]:
                    peak.update(
                        val=v,
                        z=pl["z0"] + (iw + 0.5) * pixelsize * pitch,
                        x=pl["x_anode"] + sgn * (it + 0.5) * pixelsize * tick_cm)

    allvals = np.concatenate(
        [blocks[(ap, fn)].ravel() for ap in apas for fn, *_ in faces
         if blocks[(ap, fn)].size]) if apas else np.array([0.0])
    if vmin is None:
        vmin = float(allvals.min())
    if vmax is None:
        vmax = float(allvals.max())

    if logscale:
        norm, draw_cmap, _ = _log_norm_cmap(cmap, vmin, vmax)
        imkw = dict(norm=norm, cmap=draw_cmap, interpolation="nearest", rasterized=True)
    else:
        imkw = dict(vmin=vmin, vmax=vmax, cmap=cmap, interpolation="nearest", rasterized=True)

    fig, ax = plt.subplots(1, 1, figsize=(7.5, 11.0))
    for ap in apas:
        pl = geom.tiled_placement("pdhd", None, ap)
        z0, xw = pl["z0"], pl["x_anode"]
        for fname, lo, hi, sgn in faces:
            sub = blocks[(ap, fname)]
            if sub.size == 0:
                continue
            nw, nt = sub.shape
            zhi = z0 + nw * pixelsize * pitch
            dmax = nt * pixelsize * tick_cm
            img = sub.transpose()                 # rows=ticks, cols=wires
            if sgn > 0:                           # drift toward +x from the wall
                ax.imshow(img, extent=[z0, zhi, xw, xw + dmax],
                          origin="lower", **imkw)
            else:                                 # drift toward -x from the wall
                ax.imshow(img, extent=[z0, zhi, xw - dmax, xw],
                          origin="upper", **imkw)
        # APA z-slab active edges as light vertical guides + an APA number label
        ax.axvline(pl["zc"] - half, color="0.35", lw=0.7, ls="-", alpha=0.6)
        ax.axvline(pl["zc"] + half, color="0.35", lw=0.7, ls="-", alpha=0.6)
        if apa_labels:
            ax.text(pl["zc"], xw, "APA {}".format(ap), ha="center", va="center",
                    fontsize=8, color="0.9",
                    bbox=dict(boxstyle="round,pad=0.15", fc="0.15", ec="none",
                              alpha=0.5))

    # reference lines: central cathode (x=0, solid) and anode walls (+-360, dashed)
    for xval, role in frame["hlines"]:
        if role == "cathode":
            ax.axhline(xval, color="0.75", lw=1.0, ls="-", alpha=0.8)
        else:
            ax.axhline(xval, color="0.5", lw=0.8, ls="--", alpha=0.7)

    # reco tracks as white polylines over the hits -- one panel, so every track
    # goes on this ax (plotted (z, x) = (col2, col0)). Drawn last => overlay.
    _overlay_tracks(tracks, lambda _ym: ax)

    if peak_cm and peak["z"] is not None:
        h = peak_cm / 2.0
        # slide the full peak_cm window inside the detector so an edge event sits
        # flush against the boundary rather than leaving blank space past it.
        ax.set_xlim(*_clamp_window(peak["z"], h, *frame["z_view"]))
        ax.set_ylim(*_clamp_window(peak["x"], h, *frame["x_view"]))
    else:
        ax.set_xlim(*frame["z_view"])
        ax.set_ylim(*frame["x_view"])
    ax.set_aspect("equal", adjustable="box")
    ax.set_xlabel("beam z (cm)")
    ax.set_ylabel(frame["panel_label"](0, 0.0))

    fig.subplots_adjust(left=0.12, right=0.84, top=0.93, bottom=0.07)
    suptitle = (suptitle or "ProtoDUNE-HD collection-plane view") \
        + _pixel_tag(pixelsize, reduce)
    re_label = _run_event_label(run_event)
    if re_label:
        suptitle = suptitle.rstrip() + "\n" + re_label   # 2nd line, as in panels
    fig.suptitle(suptitle)

    # colorbar at the drawn axes' real right edge (equal aspect shrinks the box)
    fig.canvas.draw()
    box = ax.get_position()
    cbx = min(box.x1 + 0.02, 0.9)
    cax = fig.add_axes([cbx, box.y0, 0.016, box.height])
    if logscale:
        sm = mpl.cm.ScalarMappable(norm=norm, cmap=draw_cmap)
    else:
        sm = mpl.cm.ScalarMappable(
            norm=mpl.colors.Normalize(vmin=vmin, vmax=vmax), cmap=cmap)
    sm.set_array([])
    cb = fig.colorbar(sm, cax=cax)
    cb.set_label("Charge/tick/channel (ke)" + (" [log]" if logscale else ""))
    _label_vmax_tick(cb, vmax, logscale)
    return fig, ax


def draw_tiled(data, grid="1x2x6", t0=0, t1=None, vmin=-2.5, vmax=10.0,
               cmap='jet', pixelsize=1, reduce='sum', only_active=True,
               apas=None, suptitle=None, caption=None, peak_cm=None,
               logscale=False, truth_vertices=None, apa_labels=True,
               truth_parts=None, run_event=None, geom_kind="fd", tracks=None,
               peak_win_cm=5.0, combine_y=True, gen_name=None,
               vertex_marker="circle"):
    """Collection-plane real-space event display: spatial z (beam) on x, drift
    (time * TIME_TICK_CM) on y, with every APA tiled at its true z position.

    Only the collection (X) plane has a clean wire->z map, so this is X-only.
    Each APA's 960 collection channels are two drift faces (480 wires each):
    face A (det_chan 1600..2079) is the -x drift volume, face B (2080..2559) the
    +x volume -- drawn below / above the anode (y=0), so the two half-drifts meet
    at the APA. The detector's two y-rows (top/bottom APAs) are separate strips,
    one Axes each; all z-columns tile along the shared x (beam) axis.

    data : 2D array or path to a .npy (n_channels x n_ticks)
    grid : detector grid token ('1x2x6'/'1x2x2'); sets APA z/y placement.
    caption : optional text drawn under the figure (e.g. the truth particle /
              momentum from the parallel truthX.h5; None -> nothing drawn).
    truth_vertices : optional list of truth-particle dicts (from truth.py, each
              with a 'pos' = (x,y,z) cm); a white '+' is drawn at each vertex on
              the matching y-row strip. None/empty -> no markers.
    truth_parts : optional full list of generator-particle dicts (truth.py); when
              given, a right-side table lists every particle's name and |p| (MeV)
              with a run/event + vertex header, and the bottom caption is dropped
              (the table carries the same info). None -> no table.
    run_event : optional {'run','subrun','event'} dict (readh5.Event.run_event) shown
              in the table header. None -> that header line is omitted.
    peak_cm : if set, crop both axes to a peak_cm x peak_cm box centred on the
              highest-charge pixel (z, drift); None (default) shows the whole
              detector.
    logscale : colour by log10 of the pixel value (LogNorm) with a positive
               floor, so faint structure shows; 0 / negative pixels are protected
               and read blue. Default False (linear).
    geom_kind : 'fd' (default; central-anode DUNE HD far detector, --grid sets the
              tiling) or 'pdhd' (ProtoDUNE-HD / NP04: two anode walls facing a
              central cathode). PDHD is handled by _draw_tiled_pdhd below, which
              shares this function's rebinning / colour / peak / crop machinery.
    combine_y : for a >1 y-row grid (1x2xN), sum the two y-row APA panes pixel-wise
              (channel level, before drawing) into one strip -- a 1xN view. The
              panes overlap in this (z, drift x) projection and an event almost
              always lands in a single y-row, so the sum is lossless and drops the
              y ambiguity. Default True; False keeps the y-rows as separate strips.
    Returns (fig, axes).
    """
    if not _HAVE_GEOM:
        raise RuntimeError("draw_tiled needs geometry.py (not importable)")
    if geom_kind == "pdhd":
        return _draw_tiled_pdhd(
            data, t0=t0, t1=t1, vmin=vmin, vmax=vmax, cmap=cmap,
            pixelsize=pixelsize, reduce=reduce, only_active=only_active,
            apas=apas, suptitle=suptitle, peak_cm=peak_cm, logscale=logscale,
            apa_labels=apa_labels, run_event=run_event, tracks=tracks,
            peak_win_cm=peak_win_cm)
    if isinstance(data, str):
        data = np.load(data, mmap_mode='r')
    nchan, nticks = data.shape
    t1 = nticks if t1 is None else t1

    z_centers, y_centers = geom.apa_centers(grid)
    gp = geom.grid_params(grid)
    n_yrow, n_zcol = gp["n_yrow"], gp["n_zcol"]
    pitch, tick_cm = geom.WIRE_PITCH_COLLECTION_CM, geom.TIME_TICK_CM
    half = geom.APA_ACTIVE_LENGTH_CM / 2.0

    n_apa = nchan // CHANS_PER_APA

    # combine_y: the detector's two y-row APA panes overlap in this (beam z, drift
    # x) projection -- same z-columns, same drift faces, just stacked in y. An
    # event almost always lands in a single y-row, so SUM the two panes pixel-wise
    # at the CHANNEL level (before any rebinning/drawing) into the y-row-0 slot of
    # each z-column and blank the partner. That collapses the 1x2xN detector into a
    # single 1xN strip, dropping the y ambiguity. Only meaningful for >1 y-row.
    combine = combine_y and n_yrow > 1
    keep_of = {}           # every APA in a z-column -> that column's kept (summed) APA
    apa_pair = {}          # kept APA -> list of APAs summed into it (for labels)
    if combine:
        data = np.array(data)                      # own writable copy (memmap/h5 -> array)
        rowcol = {geom.apa_rowcol(ap): ap for ap in range(n_apa)}
        for zc in range(n_zcol):
            aps = [rowcol[(zc, yr)] for yr in range(n_yrow) if (zc, yr) in rowcol]
            if not aps:
                continue
            keep = aps[0]                          # y-row-0 slot carries the sum
            kb = keep * CHANS_PER_APA
            acc = np.zeros((CHANS_PER_APA, nticks), dtype=float)
            for ap in aps:
                b = ap * CHANS_PER_APA
                acc += np.asarray(data[b:b + CHANS_PER_APA], dtype=float)
            data[kb:kb + CHANS_PER_APA] = acc
            for ap in aps[1:]:                     # blank the partner pane(s): not drawn
                b = ap * CHANS_PER_APA
                data[b:b + CHANS_PER_APA] = 0
            for ap in aps:
                keep_of[ap] = keep
            apa_pair[keep] = aps

    def coll_active(ap):
        """True if APA ap has any nonzero collection (X) channel."""
        base = ap * CHANS_PER_APA
        return bool(np.count_nonzero(
            np.asarray(data[base + 1600:base + CHANS_PER_APA])))

    # Decide which y-row strips to show, then draw EVERY APA in those rows (so an
    # empty APA renders as zeros -> blue, filling the detector band, rather than
    # white). "Active" (for picking rows) = nonzero collection channels, so an
    # APA lit only in induction doesn't force an otherwise-blank row.
    # An explicit --apas block is treated as a crop: only those APAs are drawn and
    # the z-axis is cropped to their span (with equal cm aspect), no blank margins.
    explicit_apas = apas is not None
    if apas is not None:
        apas = list(apas)
        rows = sorted({geom.apa_rowcol(ap)[1] for ap in apas}, reverse=True)
    elif only_active:
        active = [ap for ap in range(n_apa) if coll_active(ap)]
        if not active:
            raise ValueError("no APAs with collection signal to draw")
        rows = sorted({geom.apa_rowcol(ap)[1] for ap in active}, reverse=True)
        apas = [ap for ap in range(n_apa) if geom.apa_rowcol(ap)[1] in rows]
    else:
        rows = list(range(n_yrow - 1, -1, -1))   # +y on top
        apas = list(range(n_apa))

    # combine_y: the partner panes are now zero, so collapse to the single summed
    # strip (y-row 0). Map every selected APA to its z-column's kept APA (so an
    # explicit --apas list, which may name a partner pane, still resolves to the
    # summed one) and force a single row even under --all-apas.
    if combine:
        apas = sorted({keep_of.get(ap, ap) for ap in apas})
        rows = [0]

    # face A = -x drift (det_chan 1600..2079), face B = +x drift (2080..2559)
    faces = [("A", 1600, 2080, -1), ("B", 2080, 2560, +1)]

    # first pass: rebin every face block so a None vmin/vmax can autoscale to one
    # shared range (one ROOT-style z-axis across the whole event), and track the
    # highest-charge REGION's real (z, drift) for --peak. The peak window is
    # peak_win_cm in BOTH directions (same physical size => different pixel counts
    # along wires vs ticks, since pitch != tick_cm).
    win_r, win_c = _peak_win_pixels(peak_win_cm, pixelsize, pitch, tick_cm)
    blocks = {}
    peak = {"val": -np.inf, "z": None, "d": None, "yrow": None}
    for ap in apas:
        base = ap * CHANS_PER_APA
        zcol, aprow = geom.apa_rowcol(ap)
        z0 = z_centers[zcol] - half
        for fname, lo, hi, sgn in faces:
            sub = rebin2d(np.asarray(data[base + lo:base + hi, t0:t1]),
                          pixelsize, REDUCERS[reduce])
            blocks[(ap, fname)] = sub
            pk = _peak_index(sub, win_r, win_c)
            if pk is not None:
                iw, it, v = pk
                if v > peak["val"]:
                    peak.update(
                        val=v, yrow=aprow,
                        z=z0 + (iw + 0.5) * pixelsize * pitch,
                        d=sgn * (it + 0.5) * pixelsize * tick_cm)

    # --peak with --tiled: the peak sits in one y-row, and the other row(s) of a
    # selected block are empty, so once the peak pixel is known restrict the drawn
    # rows (and APAs) to just the peak's row -- one strip instead of an empty
    # partner row above/below it.
    if peak_cm is not None and peak["yrow"] is not None:
        rows = [peak["yrow"]]
        apas = [ap for ap in apas if geom.apa_rowcol(ap)[1] == peak["yrow"]]

    allvals = np.concatenate(
        [blocks[(ap, fn)].ravel() for ap in apas for fn, *_ in faces
         if blocks[(ap, fn)].size]) if apas else np.array([0.0])
    if vmin is None:
        vmin = float(allvals.min())
    if vmax is None:
        vmax = float(allvals.max())

    # colour scale: linear (vmin/vmax) or log (LogNorm with a positive floor so
    # 0 / negative pixels are protected and still read blue).
    # interpolation='nearest' => no antialiased resampling, so a screen pixel
    # shows an actual data sample instead of a blend of its neighbours (keeps
    # sparse single-tick TP hits from being dimmed away, esp. under --log).
    if logscale:
        norm, draw_cmap, _ = _log_norm_cmap(cmap, vmin, vmax)
        imkw = dict(norm=norm, cmap=draw_cmap, interpolation="nearest", rasterized=True)
    else:
        imkw = dict(vmin=vmin, vmax=vmax, cmap=cmap, interpolation="nearest", rasterized=True)

    # one strip per shown y-row (rows computed above); every APA in those rows is
    # drawn, so empty APAs read as zero (blue) and fill the detector band.
    # When a truth-particle table is requested, widen the figure to make room
    # for a right-side panel (the plot keeps ~14 in; the table gets the rest).
    has_table = bool(truth_parts)
    fig_w = 19.0 if has_table else 14.0
    nrow = len(rows)
    fig, axrows = plt.subplots(nrow, 1, squeeze=False, sharex=True, sharey=True,
                               figsize=(fig_w, 4.0 * nrow))
    axrows = axrows[:, 0]
    row_ax = {yr: axrows[i] for i, yr in enumerate(rows)}  # rows desc -> +y top
    if combine:
        # one strip holds the sum of both panes: route EVERY y-row (truth vertices,
        # tracks) to it, whichever y the real hit was in.
        row_ax = {yr: axrows[0] for yr in range(n_yrow)}

    im = None
    for ap in apas:
        zcol, yrow = geom.apa_rowcol(ap)
        ax = row_ax[yrow]
        z0 = z_centers[zcol] - half             # APA low-z edge
        base = ap * CHANS_PER_APA
        for fname, lo, hi, sgn in faces:
            sub = blocks[(ap, fname)]
            if sub.size == 0:
                continue
            nw, nt = sub.shape
            zhi = z0 + nw * pixelsize * pitch
            dmax = nt * pixelsize * tick_cm
            img = sub.transpose()               # rows=ticks, cols=wires
            if sgn > 0:                         # +x: anode (tick0) at y=0, up
                ax.imshow(img, extent=[z0, zhi, 0, dmax], origin="lower",
                          aspect="auto", **imkw)
            else:                               # -x: anode at y=0, down
                im0 = ax.imshow(img, extent=[z0, zhi, -dmax, 0], origin="upper",
                                aspect="auto", **imkw)
                im = im0
        # APA footprint in z: ACTIVE wire area (solid) nested in the PHYSICAL
        # frame (dashed, ~0.8 cm wider each side), + the anode plane at drift
        # x=0 where the two half-drifts meet.
        zc_ap = z_centers[zcol]
        z_ph = geom.APA_PHYS_LENGTH_CM / 2.0
        ax.axvline(zc_ap - half, color="0.35", lw=0.7, ls="-", alpha=0.75)
        ax.axvline(zc_ap + half, color="0.35", lw=0.7, ls="-", alpha=0.75)
        ax.axvline(zc_ap - z_ph, color="0.6", lw=0.6, ls="--", alpha=0.6)
        ax.axvline(zc_ap + z_ph, color="0.6", lw=0.6, ls="--", alpha=0.6)
        ax.axhline(0.0, color="0.25", lw=0.8, alpha=0.7)
        # APA (detector) number at the top of its z-slab, so numbering is
        # verifiable (x = z in data cm, y = axes fraction via get_xaxis_transform)
        if apa_labels:
            # combined: label the strip with both summed APA numbers (e.g. "APA 0+1")
            lbl = ("APA " + "+".join(str(a) for a in apa_pair[ap])) if combine \
                else "APA {}".format(ap)
            ax.text(z_centers[zcol], 0.98, lbl,
                    transform=ax.get_xaxis_transform(), ha="center", va="top",
                    fontsize=8, color="0.85",
                    bbox=dict(boxstyle="round,pad=0.15", fc="0.15", ec="none",
                              alpha=0.55))

    equal = False
    if peak_cm and peak["z"] is not None:
        h = peak_cm / 2.0
        # keep the full peak_cm window but slide it inside the detector so an edge
        # event sits flush against the boundary (no blank margin past the detector).
        xlim = _clamp_window(peak["z"], h, *gp["z"])
        ylim = _clamp_window(peak["d"], h, *gp["x"])
        equal = True
    elif explicit_apas:
        # crop z to just the requested APAs' span (no blank margins) and use
        # equal cm scaling on both axes so the block isn't distorted.
        zc = [z_centers[geom.apa_rowcol(ap)[0]] for ap in apas]
        xlim = (min(zc) - half, max(zc) + half)
        ylim = gp["x"]
        equal = True
    else:
        # whole-detector view: keep equal cm scaling on both axes so a track's
        # real angle is preserved (drift x : beam z = 1:1) instead of being
        # stretched horizontally to fill the frame.
        xlim, ylim = gp["z"], gp["x"]
        equal = True
    # iterate the actual Axes (rows[i] <-> axrows[i]); in combine mode row_ax maps
    # several y-rows onto the one strip, so going by axrows avoids double-drawing.
    for i, ax in enumerate(axrows):
        if combine:
            ax.set_ylabel("y range [{:.0f}, {:.0f}] cm\ndrift x (cm)".format(
                gp["y"][0], gp["y"][1]))
        else:
            yrow = rows[i]
            ax.set_ylabel("y-row {} ({:+.0f} cm)\ndrift x (cm)".format(
                yrow, y_centers[yrow]))
        ax.set_xlim(xlim)
        ax.set_ylim(ylim)
        # cathodes: drift-cell edges at +-X_CATHODE_CM (where x_range is set)
        for xc in gp["x"]:
            ax.axhline(xc, color="0.5", lw=0.6, ls="-", alpha=0.5)
        if equal:
            ax.set_aspect("equal", adjustable="box")
    axrows[-1].set_xlabel("beam z (cm)")

    # White '+' at each truth vertex: this view is (beam z, drift x), so plot at
    # (pos_z, pos_x) on the strip whose y-row centre is nearest the vertex's y.
    for q in (truth_vertices or []):
        vx, vy, vz = q["pos"]            # x=drift, y=vertical, z=beam (cm)
        yrow = int(np.argmin([abs(vy - yc) for yc in y_centers]))
        ax = row_ax.get(yrow)
        if ax is None:
            continue                     # vertex's y-row not among the shown rows
        _draw_vertex_marker(ax, vz, vx, vertex_marker)

    # Reco tracks as white polylines OVER the hits (drawn last => overlay). This
    # view is (beam z, drift x), so plot (pos_z, pos_x); route each track to the
    # strip whose y-row centre is nearest the track's mean y. Points are already
    # trajectory-ordered, so a plain line through them traces the track (it may
    # cross the anode y=0 or a cathode -- that is real, not a glitch).
    _overlay_tracks(tracks, lambda ym: row_ax.get(
        int(np.argmin([abs(ym - yc) for yc in y_centers]))))

    # caption is suppressed when the right-side table is shown (it carries the
    # same info and more); keep the deeper bottom margin only for a caption.
    show_caption = bool(caption) and not has_table
    plot_right = 0.62 if has_table else 0.9
    bottom = 0.22 if show_caption else 0.1   # room so caption clears the x-label
    fig.subplots_adjust(left=0.09, right=plot_right, top=0.92, bottom=bottom,
                        hspace=0.12)
    # Put the colorbar right after the LAST APA: when equal aspect shrinks the
    # axes, a fixed x leaves the scale stranded far to the right, so place it at
    # the drawn axes' real right edge. Draw first to realize the box positions.
    # Build it from an explicit ScalarMappable so the scale renders no matter
    # which drift faces drew an image.
    fig.canvas.draw()
    boxes = [ax.get_position() for ax in axrows]
    x1 = max(b.x1 for b in boxes)
    y0 = min(b.y0 for b in boxes)
    y1 = max(b.y1 for b in boxes)
    cb_cap = 0.66 if has_table else 0.94     # keep the bar clear of the table
    cbx = min(x1 + 0.012, cb_cap)            # colorbar left edge
    cax = fig.add_axes([cbx, y0, 0.012, y1 - y0])
    if logscale:
        sm = mpl.cm.ScalarMappable(norm=norm, cmap=draw_cmap)
    else:
        sm = mpl.cm.ScalarMappable(
            norm=mpl.colors.Normalize(vmin=vmin, vmax=vmax), cmap=cmap)
    sm.set_array([])
    cb = fig.colorbar(sm, cax=cax)
    cb.set_label("Charge/tick/channel (ke)" + (" [log]" if logscale else ""))
    _label_vmax_tick(cb, vmax, logscale)

    # right-side truth table (run/event, vertex, particle list + momenta),
    # tucked just right of the colorbar (+ its label) so it tracks the plot/bar
    # and the empty space ends up on the far right, easy to crop off.
    if has_table:
        vtx = tuple(float(v) for v in truth_parts[0]["pos"])
        tbl_left = cbx + 0.012 + 0.045       # bar width + its vertical label
        _draw_truth_table(fig, (tbl_left, 0.995, y0, y1), truth_parts,
                          run_event=run_event, vertex=vtx, gen_name=gen_name)

    suptitle = (suptitle or "collection-plane real-space event") \
        + _pixel_tag(pixelsize, reduce)
    fig.suptitle(suptitle, x=(0.09 + plot_right) / 2.0 if has_table else 0.5)
    if show_caption:
        fig.text(0.5, 0.06, caption, ha="center", va="bottom", fontsize=11)
    return fig, axrows


def _str2bool(s):
    """argparse type: true/false (and yes/no, on/off, 1/0), case-insensitive."""
    if isinstance(s, bool):
        return s
    v = str(s).strip().lower()
    if v in ("true", "t", "yes", "y", "1", "on"):
        return True
    if v in ("false", "f", "no", "n", "0", "off"):
        return False
    raise argparse.ArgumentTypeError("expected true/false, got {!r}".format(s))


def _float_or_auto(s):
    """argparse type: a float, or 'auto'/'' -> None (meaning autoscale)."""
    if s is None or str(s).strip().lower() in ("auto", ""):
        return None
    return float(s)


def _active_channel_range(data):
    """Return (first, last+1) channels that carry any nonzero signal."""
    a = np.asarray(data)
    nz = np.nonzero(np.count_nonzero(a, axis=1))[0]
    if nz.size == 0:
        return 0, a.shape[0]
    return int(nz[0]), int(nz[-1]) + 1


def _render_event(ev, args, out_path, pdf=None):
    """Draw the one event `ev` is currently pointed at. If `pdf` (an open
    matplotlib PdfPages) is given, append the figure as one page to it; else save
    it to out_path, or show it if both are None. Called once per event by main()'s
    loop -- for --onepdf the whole loop shares a single pdf, one event per page."""
    data = ev.wires
    if ev.n_events > 1:
        print("event {} of {}  (id {})".format(
            ev.event_pos, ev.n_events, ev.event_id))
    print("loaded {}  shape={}  dtype={}".format(args.file, data.shape, data.dtype))
    rinfo = ev.run_event                       # info/info -> generator/info -> name
    # Reco tracks (present in DATA and MC) to overlay, unless --tracks off.
    trk_segs = ev.tracks(max_step_cm=args.track_gap) if args.tracks == "on" else None
    if trk_segs:
        print("reco: {} track(s) to overlay".format(len(trk_segs)))

    if args.tiled:
        apas = None
        if args.apas:
            apas = [int(x) for x in args.apas.split(',') if x != '']
        # MC truth table/caption/vertex: only when the event has a generator
        # group (load_truth returns [] for raw data, older dumps, or a .npy with
        # no truth) -- then no table, no caption, no vertex marker (silent skip).
        caption, tverts, tparts, gen_name = None, None, None, None
        if _HAVE_TRUTH:
            allparts = truthmod.load_truth(ev)              # all gen particles ([] if none)
            if allparts:
                gen_name = ev.generator_name                # 'generator' or 'marley' (SNB)
                print("truth from generator group: {}".format(gen_name))
                # Default: show the initial state (beam nu + target) and the
                # final state Geant4 actually tracks out of the nucleus. The
                # intermediate particles (resonances that decayed and FSI-
                # absorbed hadrons) stay inside the nucleus, so they are hidden
                # unless --show_int (then parenthesised); the non-observable
                # bookkeeping (GENIE pseudo + bare partons: quarks, diquarks,
                # strings) needs --show_genie on top of that.
                def _keep(q):
                    if q.get("role") in ("initial", "final"):
                        return True
                    if not args.show_int:
                        return False
                    return args.show_genie or not truthmod.is_unphysical(q)
                tparts = [q for q in allparts if _keep(q)]
                tverts = tparts[:1] if tparts else None         # one + at vertex
                caption = truthmod.describe(                     # fallback (no table)
                    [q for q in tparts if q.get("role") == "final"], tex=True)
                nfin = sum(1 for q in tparts if q.get("role") == "final")
                nini = sum(1 for q in tparts if q.get("role") == "initial")
                print("truth: {} final-state + {} initial at vertex {}"
                      " ({} intermediate/pseudo hidden)".format(
                          nfin, nini, truthmod.vertex_of(allparts),
                          len(allparts) - len(tparts)))
            elif args.truth:
                print("truth: no generator group in", args.truth)
        kind = geom.resolve_geom_kind(args.geom, args.file)
        if kind == "pdhd":
            fig, axes = draw_tiled(
                data, geom_kind="pdhd", t0=args.t0, t1=args.t1,
                vmin=args.vmin, vmax=args.vmax, cmap=args.cmap,
                pixelsize=args.pixelsize, reduce=args.rebin,
                only_active=not args.all_apas, apas=apas, peak_cm=args.peak,
                peak_win_cm=args.peak_window,
                logscale=args.log, apa_labels=args.apa_labels, run_event=rinfo,
                tracks=trk_segs, suptitle="ProtoDUNE-HD collection-plane view")
            print("drew tiled PDHD real-space event")
        else:
            fig, axes = draw_tiled(
                data, grid=args.grid, t0=args.t0, t1=args.t1,
                vmin=args.vmin, vmax=args.vmax, cmap=args.cmap,
                pixelsize=args.pixelsize, reduce=args.rebin,
                only_active=not args.all_apas, apas=apas, peak_cm=args.peak,
                peak_win_cm=args.peak_window,
                logscale=args.log, caption=caption, truth_vertices=tverts,
                apa_labels=args.apa_labels, truth_parts=tparts, run_event=rinfo,
                tracks=trk_segs, combine_y=args.combineY, gen_name=gen_name,
                vertex_marker=args.vertex_marker,
                suptitle="collection-plane view")
            print("drew tiled real-space event ({} grid{})".format(
                args.grid, ", y-rows summed" if args.combineY else ""))
    elif args.panels:
        apas = None
        if args.apas:
            apas = [int(x) for x in args.apas.split(',') if x != '']
        if args.view:
            views = [args.view]
        else:
            views = [v.strip().upper() for v in args.views.split(',') if v.strip()]
        fig, axes = draw_apa_panels(
            data, apas=apas, views=views, t0=args.t0, t1=args.t1,
            vmin=args.vmin, vmax=args.vmax, cmap=args.cmap,
            only_active=not args.all_apas, pixelsize=args.pixelsize,
            reduce=args.rebin, real=args.real, grid=args.grid, logscale=args.log,
            suptitle="wire signals by APA / view", run_event=rinfo)
        print("drew {} APA rows x {} views".format(len(axes), len(views)))
    else:
        if args.view:
            print("note: --view only selects columns in --panels; the default "
                  "single-image mode shows ALL channels (drift vs channel). For "
                  "a spatial collection ({}) view in 1x2x6 cm coordinates use "
                  "--tiled (z on x, drift on y, APAs placed at their true z).".
                  format(args.view))
        if args.real:
            print("note: --real applies to --panels (per-APA/view); "
                  "ignored for the single-image mode (x axis mixes views).")
        c0, c1 = args.c0, args.c1
        if args.active:
            c0, c1 = _active_channel_range(data)
            print("active channels: {}:{}".format(c0, c1))
        fig, ax, im = draw_wires(data, c0=c0, c1=c1, t0=args.t0, t1=args.t1,
                                 vmin=args.vmin, vmax=args.vmax, cmap=args.cmap,
                                 pixelsize=args.pixelsize, reduce=args.rebin,
                                 logscale=args.log)
        fig.tight_layout()

    # bbox_inches="tight" crops the saved output to the actual drawn content (axes,
    # labels, title, truth table) so the wide reserved side margins do not leave a
    # huge band of white space for narrow (few-APA) events.
    if pdf is not None:
        pdf.savefig(fig, dpi=args.dpi, bbox_inches="tight", pad_inches=0.1)
        print("added event {} as a PDF page".format(ev.event_pos))
        plt.close(fig)        # free it so a long --first..--last loop doesn't pile up figures
    elif out_path:
        fig.savefig(out_path, dpi=args.dpi, bbox_inches="tight", pad_inches=0.1)
        print("saved", out_path)
        plt.close(fig)        # free it so a long --first..--last loop doesn't pile up figures
    else:
        plt.show()


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('-f', '--file', default='dump_wires.npy',
                   help='input event: a .npy / .npy.gz wire array, or a '
                        'combined .h5 / .h5.gz (wires/wires + truth)')
    p.add_argument('-c0', type=int, default=0, help='first channel')
    p.add_argument('-c1', type=int, default=None, help='last channel (exclusive)')
    p.add_argument('-t0', type=int, default=0, help='first tick')
    p.add_argument('-t1', type=int, default=None, help='last tick (exclusive)')
    p.add_argument('--vmin', type=_float_or_auto, default=-2.5,
                   help="color-scale minimum, or 'auto' for the data min")
    p.add_argument('--vmax', type=_float_or_auto, default=10.0,
                   help="color-scale maximum (fixed value, e.g. --vmax 1000), "
                        "or 'auto' for the data max (ROOT-style). Handy with "
                        "--rebin sum.")
    p.add_argument('--autoscale', action='store_true',
                   help="autoscale the maximum to the data (same as --vmax auto)")
    p.add_argument('--cmap', default='microboone',
                   help="colormap (default microboone: MicroBooNE/TITUS navy-cyan"
                        "-green-yellow-red, 0 reads navy; also 'blueorange' "
                        "(blue->orange), cividis (blue->yellow), jet, etc.)")
    p.add_argument('--log', action='store_true',
                   help="log color scale (LogNorm) with a positive floor; 0 and "
                        "negative pixels are protected and read blue. The floor "
                        "is --vmin if positive, else 1.0")
    p.add_argument('--active', action='store_true',
                   help='auto-crop to channels with any nonzero signal')
    p.add_argument('--panels', action='store_true',
                   help='draw a grid of per-APA, per-view (U/V/X) panels')
    p.add_argument('--tiled', action='store_true',
                   help='collection-plane real-space event: z (beam) on x with '
                        'APAs tiled at their true z, drift (time*cm) on y, the '
                        'two drift faces split across the anode (X view only)')
    p.add_argument('--peak', nargs='?', type=float, const=50.0, default=None,
                   metavar='CM',
                   help='with --tiled, crop to a CM x CM box (default 50) around '
                        'the highest-charge REGION (see --peak-window), and draw '
                        'only the y-row it falls in; omit to show the whole detector')
    p.add_argument('--peak-window', type=float, default=5.0, metavar='CM',
                   dest='peak_window',
                   help='for --peak: average over a CM x CM physical window (same '
                        'size along wires and drift) when locating the peak region, '
                        'so one hot cell cannot hijack the crop box (default 5 cm; '
                        'use 0 for the old single-pixel argmax)')
    p.add_argument('--apas', type=str, default=None,
                   help='comma-separated APA indices for --panels '
                        '(default: APAs with signal)')
    p.add_argument('--views', type=str, default='U,V,X',
                   help='comma-separated views for --panels (default U,V,X; '
                        'collection is X not Z)')
    p.add_argument('--view', choices=['U', 'V', 'X'], default=None,
                   help='show a single view (U, V, or X=collection); '
                        'overrides --views for --panels')
    p.add_argument('--all-apas', action='store_true',
                   help='with --panels, show every APA, not just active ones')
    p.add_argument('--real', action='store_true',
                   help='with --panels, label axes in real cm via geometry.py '
                        '(collection wire->beam z, tick->drift; approximate)')
    p.add_argument('--grid', default='1x2x6',
                   choices=(list(geom.GRIDS) if _HAVE_GEOM else ['1x2x6', '1x2x2']),
                   help='detector grid (default 1x2x6); not in the .npy name, so '
                        'set it for --real APA positions. #APAs comes from the data')
    p.add_argument('--geom', default=None,
                   choices=['fd', 'pdhd'],
                   help="detector geometry for --tiled: 'fd' (default, DUNE HD "
                        "far detector: central anode, outer cathodes, --grid sets "
                        "the APA tiling) or 'pdhd' (ProtoDUNE-HD / NP04: two anode "
                        "walls at x=+-360 cm facing a central cathode at x=0, 4 "
                        "APAs). Not in the .npy name, so pass it for PDHD data")
    p.add_argument('--pixelsize', '-p', type=int, default=1,
                   help='combine NxN (channel x tick) pixels into one '
                        '(default 1 = no rebinning)')
    p.add_argument('--rebin', choices=['sum', 'mean', 'max'], default='sum',
                   help='how to combine rebinned pixels (default sum); '
                        'sum raises values up to N^2, so raise --vmax')
    p.add_argument('--truth', default=None, metavar='TRUTH.H5',
                   help='generator truth file (truthX.h5) for --tiled: writes the '
                        'primary particle type + momentum under the image. If '
                        'omitted, the parallel truthX.h5 next to the eventX.npy '
                        'is used when present; if there is no truth file, none '
                        'of this is drawn')
    p.add_argument('--vertex-marker', dest='vertex_marker',
                   choices=['plus', 'circle', 'none'], default='circle',
                   help="with --tiled, how to mark the truth vertex: 'circle' (a "
                        "faint open ring ~20 px across, centre clear so a small/low-"
                        "energy start under it stays visible; default), 'plus' (a "
                        "small semi-transparent +), or 'none'")
    p.add_argument('--show_int', action='store_true',
                   help='with --tiled + a truth file, also list the intermediate '
                        'particles (resonances/partons that decayed and FSI-'
                        'absorbed hadrons -- the stuff that stays inside the '
                        'nucleus) in the truth table, in parentheses; default '
                        'off, so only the Geant4-tracked final state and the '
                        'initial state (beam nu + target) are shown')
    p.add_argument('--show_genie', action='store_true',
                   help='with --tiled and --show_int, also include the non-'
                        'observable bookkeeping objects (GENIE pseudo-particles '
                        'HadrBlob/nuclRemn/..., and bare partons: quarks, '
                        'diquarks, hadronisation strings) among the parenthesised '
                        'intermediate rows; default off')
    p.add_argument('--no-apa-labels', dest='apa_labels', action='store_false',
                   help='with --tiled, hide the "APA N" number labels '
                        '(shown by default)')
    p.add_argument('--combineY', dest='combineY', nargs='?', const=True,
                   default=True, type=_str2bool, metavar='BOOL',
                   help='with --tiled on a two-y-row detector (1x2xN), SUM the two '
                        'y-row APA panes pixel-wise into one strip -- a 1xN view '
                        '(the panes overlap in the beam-z/drift-x projection and an '
                        'event almost always lands in just one). Default True; pass '
                        '--combineY=False to keep the two y-rows as separate strips')
    p.add_argument('--tracks', choices=['on', 'off'], default='on',
                   help='with --tiled, overlay reco tracks (reco/tracks) as '
                        'white lines through each track\'s points, drawn over '
                        'the hits (default on; reco is present in data and MC)')
    p.add_argument('--track-gap', type=float, default=5.0, metavar='CM',
                   dest='track_gap',
                   help='break a reco-track polyline where the step between '
                        'consecutive points exceeds CM (default 5). Points '
                        'within a track are sub-cm apart, but pandora sometimes '
                        'stores a point well off its neighbours; this stops a '
                        'line being drawn across that gap. 0 disables')
    p.add_argument('--event', default=None, metavar='SEL',
                   help='for a MULTI-event file (/run/event/...), draw a SINGLE '
                        'event: an index (0-based), a run/event id (e.g. '
                        '74574126/69301), or an event number as eNNN (e.g. '
                        'e69310). Overrides --first/--last. See --list-events.')
    p.add_argument('--first', type=int, default=0, metavar='I',
                   help='first event index to draw in a multi-event file '
                        '(default 0). With --last, loops the range and writes one '
                        'output file per event (the event index is appended to '
                        '-o). Defaults --first 0 --last 0 = just the one event.')
    p.add_argument('--last', type=int, default=0, metavar='I',
                   help='last event index (inclusive) to draw (default 0). '
                        'Clamped to the number of events in the file.')
    p.add_argument('--list-events', action='store_true', dest='list_events',
                   help='list the run/event pairs in a multi-event file (index, '
                        'id, run, event) and exit, without drawing')
    p.add_argument('--deprecate', choices=['off', 'warn', 'error'], default=None,
                   help='how to treat the legacy one-event-per-file .npy input '
                        '(off=silent, warn=one-time notice, error=refuse it). '
                        'Default comes from $READH5_DEPRECATE, else warn. The '
                        'combined .h5 is never affected')
    p.add_argument('-o', '--out', default=None, help='save image to this path')
    p.add_argument('--onepdf', action='store_true',
                   help='with --first/--last (or --all), write every event into a '
                        'SINGLE multi-page PDF (one event per page) at -o instead '
                        'of a separate file per event; -o is forced to .pdf')
    p.add_argument('--dpi', type=int, default=150,
                   help='output resolution for raster formats (default 150); '
                        'raise it (e.g. --dpi 300) for crisper labels and the '
                        'vertex + when zooming, or save to a .pdf/.svg path for '
                        'fully vector text and lines (the charge image stays '
                        'rasterized so the file stays small)')
    args = p.parse_args()
    if args.autoscale:
        args.vmax = None  # autoscale the maximum to the data

    # --list-events: print the run/event header of a multi-event file and stop.
    if args.list_events:
        rows = readh5.event_table(args.file)
        print("{} event(s) in {}".format(len(rows), args.file))
        meta = readh5.file_metadata(args.file)     # provenance, if the file has it
        if meta:
            src = meta.get("name") or meta.get("raw")
            if src:
                print("  source: {}".format(src))
            if meta.get("namespace"):
                print("  namespace: {}".format(meta["namespace"]))
        for r in rows:
            sub = r.get("subrun")
            subtxt = "  subrun {}".format(sub) if sub is not None else ""
            print("  [{:4d}]  {:<24}  run {}{}  event {}".format(
                r["pos"], r["id"] or "(single)", r["run"], subtxt, r["event"]))
        return

    # One container reads the event (wires + run/event + MC truth + reco tracks);
    # the rest of main() just asks it for what it needs. --truth, if given,
    # points at a separate truth h5 for a bare .npy; a combined .h5 carries its own.
    # --event picks one event out of a multi-event (/run/event/...) file.
    ev = readh5.Event(args.file, truth_path=args.truth, event=args.event,
                      deprecate=args.deprecate)
    # Which events to render: --event picks ONE (by index / id / eNNN); otherwise
    # the --first..--last index range (default 0..0 = just the first event, so the
    # old single-event behaviour is unchanged). One output file per event: when
    # more than one is drawn, the event index is appended to -o (foo.png ->
    # foo_0.png, foo_1.png, ...). select_event() switches event on the open file.
    if args.event is not None:
        indices = [ev.event_pos]
    else:
        n_ev = ev.n_events
        lo, hi = max(0, args.first), min(n_ev - 1, args.last)
        if hi < lo:
            raise SystemExit("--first {} > --last {} (file has {} event(s))".format(
                args.first, args.last, n_ev))
        indices = list(range(lo, hi + 1))
    multi = len(indices) > 1
    # Tag the output name with the event range drawn, then (if --peak) the crop size,
    # both before the extension: foo.png -> foo_<first>_<last>_peak_50.png. The range
    # tag marks a quick test (foo_0_0_...) apart from a full run (foo_0_99_...); it is
    # added only for the --first/--last range mode (not an explicit single --event).
    # Applied once to -o, so per-event files and the single --onepdf file both carry
    # the tags (the per-event index is appended afterwards: foo_0_99_peak_50_7.png).
    if args.out and args.event is None:
        _b, _e = os.path.splitext(args.out)
        args.out = "{}_{}_{}{}".format(_b, lo, hi, _e)
    if args.out and args.peak is not None:
        _b, _e = os.path.splitext(args.out)
        args.out = "{}_peak_{:g}{}".format(_b, args.peak, _e)
    # --onepdf: every event goes into ONE multi-page PDF (one event per page)
    # instead of a separate file each. Needs -o to name the file (forced to .pdf).
    if args.onepdf:
        if not args.out:
            raise SystemExit("--onepdf needs -o FILE.pdf to write the pages to")
        from matplotlib.backends.backend_pdf import PdfPages
        base, ext = os.path.splitext(args.out)
        pdf_path = args.out if ext.lower() == ".pdf" else base + ".pdf"
        with PdfPages(pdf_path) as pdf:
            for pos in indices:
                ev.select_event(pos)
                _render_event(ev, args, None, pdf=pdf)
        print("wrote {} page(s) to {}".format(len(indices), pdf_path))
        return
    for pos in indices:
        ev.select_event(pos)
        out_path = args.out
        if out_path and multi:
            base, ext = os.path.splitext(out_path)
            out_path = "{}_{}{}".format(base, ev.event_pos, ext)
        _render_event(ev, args, out_path)


if __name__ == '__main__':
    main()
