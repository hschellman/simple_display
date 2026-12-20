#!/bin/bash
# modified using Claude Code with claude-opus-4-8 by H. Schellman on 2026-12-18 at 20:42 UTC
# modified using Claude Code with claude-opus-4-8 by H. Schellman on 2026-12-19 at 17:31 UTC
# modified using Claude Code with claude-opus-4-8 by H. Schellman on 2026-12-20 at 00:24 UTC
# modified using Claude Code with claude-opus-4-8 by H. Schellman on 2026-12-20 at 00:40 UTC
# Draw many events' U/V/X per-APA panel views from a multi-event .h5 in ONE
# draw_wires.py run (it loops --first..--last itself). Same logic as drawmany.sh,
# but with --panels --views=U,V,X instead of --tiled. Default: one png per event
# in png/. With --onepdf: all events in ONE multi-page pdf (one per page) in pdf/.
path=$1
num=$2
if [ -z "$num" ]; then
  echo "Usage: $0 <path> <num> [--onepdf] [extra draw_wires flags]"
  echo "  <path>    a multi-event .h5 file."
  echo "  <num>     NUMBER of events to draw, not an index: draws events"
  echo "            0..<num>-1 (so 10 means the first 10 events, 0..9)."
  echo "  --onepdf  combine every event into ONE multi-page PDF (pdf/name.pdf,"
  echo "            one event per page) instead of a png per event (png/name_i.png)."
  echo "  Everything after <num> is passed straight through to draw_wires.py, e.g."
  echo "    --views=X     pick the panel planes (default U,V,X if you omit --views)"
  echo "    --show_int    also list the intermediate (parenthesised) particles"
  echo "    --show_genie  with --show_int, add partons/pseudo too (default: off)"
  echo "  e.g.  $0 \$THEFILE 10 --onepdf   # first 10 events, one combined PDF"
  exit 1
fi
# Pull --onepdf out of the pass-through args (it is handled here AND forwarded to
# draw_wires.py); everything else after <num> flows straight through (e.g.
# --show_int). The old spelling --allpdf is rejected so the name stays consistent.
onepdf=0
have_views=0          # did the caller pass their own --views/--view?
rest=()
for a in "${@:3}"; do
  case "$a" in
    --onepdf)        onepdf=1 ;;
    --allpdf)        echo "error: there is no --allpdf flag; use --onepdf" >&2; exit 2 ;;
    --views|--views=*|--view|--view=*) have_views=1; rest+=("$a") ;;
    *)               rest+=("$a") ;;
  esac
done

# Default the panel columns to all three wire planes, but only if the caller did
# not pass their own --views/--view -- so e.g. "--views=X" or "--view V" wins.
viewsel=(--views=U,V,X)
[ "$have_views" -eq 1 ] && viewsel=()

localname=$(basename "$path" .h5)   # strip .h5 so files are name_views_0.png, not name.h5_...

# --- optional truth-table flags: append them after <num> and they flow in
#     here via "${rest[@]}" (see the Usage block above) -------------------
#   --show_int    ALSO show the INTERMEDIATE STATES in the truth table, in
#                 parentheses -- the resonances (rho, Delta, Sigma*, N*...)
#                 and FSI-absorbed hadrons that stay inside the nucleus.
#   --show_genie  with --show_int, also add the bare partons (quarks,
#                 diquarks, strings) and GENIE pseudo-particles.
# Default (no extra flag): only the initial state (beam nu + target) and the
# Geant4-tracked final state are listed.
# num = number of events to draw (indices 0..num-1), matching drawmany.sh.
# draw_wires.py loops --first..--last itself.
if [ "$onepdf" -eq 1 ]; then
  # one multi-page pdf, one event per page (vector text/lines; charge image stays
  # raster, so --dpi sets its resolution -- 600 for crisp zoomed-in hits).
  outdir=pdf
  mkdir -p "$outdir"
  python draw_wires.py -f "${path}" --first=0 --last=$((num-1)) --panels "${viewsel[@]}" \
    --pixelsize=1 --log -o "${outdir}/${localname}_views.pdf" --onepdf --all-apas \
    --vmax 500 --dpi 600 "${rest[@]}"
else
  # one png per event: draw_wires.py appends the event index to -o, so this run
  # writes ${localname}_views_0.png ... ${localname}_views_$((num-1)).png into png/.
  outdir=png
  mkdir -p "$outdir"
  python draw_wires.py -f "${path}" --first=0 --last=$((num-1)) --panels "${viewsel[@]}" \
    --pixelsize=1 --log -o "${outdir}/${localname}_views.png" --all-apas \
    --vmax 500 --dpi 300 "${rest[@]}"
fi

# example:
# export THEFILE=/Volumes/DUNE_data/atmos/atmnu_..._reco2_event_100.h5
# ./draw_views.sh $THEFILE 10              # first 10 events, one png each in png/
# ./draw_views.sh $THEFILE 10 --onepdf     # first 10 events, one combined pdf in pdf/
#   NB: the "10" is the NUMBER of events (draws the first 10, indices 0..9), NOT
#   an event index or a page number.
