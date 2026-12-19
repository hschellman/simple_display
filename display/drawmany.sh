#!/bin/bash
# modified using Claude Code with claude-opus-4-8 by H. Schellman on 2026-12-17 at 00:07 UTC
# modified using Claude Code with claude-opus-4-8 by H. Schellman on 2026-12-19 at 17:31 UTC
# modified using Claude Code with claude-opus-4-8 by H. Schellman on 2026-12-19 at 18:00 UTC
# modified using Claude Code with claude-opus-4-8 by H. Schellman on 2026-12-19 at 21:30 UTC
# Draw many events from a multi-event .h5 in ONE draw_wires.py run (it loops
# --first..--last itself). Default: one png per event in png/. With --onepdf:
# all events in ONE multi-page pdf (one event per page) in pdf/.
path=$1
num=$2
if [ -z "$num" ]; then
  echo "Usage: $0 <path> <num> [--onepdf] [extra draw_wires flags]"
  echo "  --onepdf  combine every event into ONE multi-page PDF (pdf/name.pdf,"
  echo "            one event per page) instead of a png per event (png/name_i.png)."
  echo "  e.g. add --show_int to also list the intermediate (parenthesised)"
  echo "  particles, or --show_genie for partons/pseudo too (default: off)."
  exit 1
fi
# Pull --onepdf out of the pass-through args (it is handled here AND forwarded to
# draw_wires.py); everything else after <num> flows straight through (e.g.
# --show_int). The old spelling --allpdf is rejected so the name stays consistent.
onepdf=0
rest=()
for a in "${@:3}"; do
  case "$a" in
    --onepdf) onepdf=1 ;;
    --allpdf) echo "error: there is no --allpdf flag; use --onepdf" >&2; exit 2 ;;
    *)        rest+=("$a") ;;
  esac
done

localname=$(basename "$path" .h5)   # strip .h5 so files are name_0.png, not name.h5_0.png

# --- optional truth-table flags: append them after <num> and they flow in
#     here via $extra (see the Usage block above) -------------------------
#   --show_int    ALSO show the INTERMEDIATE STATES in the truth table, in
#                 parentheses -- the resonances (rho, Delta, Sigma*, N*...)
#                 and FSI-absorbed hadrons that stay inside the nucleus.
#   --show_genie  with --show_int, also add the bare partons (quarks,
#                 diquarks, strings) and GENIE pseudo-particles.
# Default (no extra flag): only the initial state (beam nu + target) and the
# Geant4-tracked final state are listed.
# num = number of events to draw (indices 0..num-1), matching the other drivers.
# draw_wires.py loops --first..--last itself.
if [ "$onepdf" -eq 1 ]; then
  # one multi-page pdf, one event per page (vector text/lines; charge image stays
  # raster, so --dpi sets its resolution -- 600 for crisp zoomed-in hits).
  outdir=pdf
  mkdir -p "$outdir"
  python draw_wires.py -f "${path}" --first=0 --last=$((num-1)) --tiled --pixelsize=1 --log \
    -o "${outdir}/${localname}.pdf" --onepdf --all-apas --vmax 500 --dpi 600 \
    --no-apa-labels "${rest[@]}"
else
  # one png per event: draw_wires.py appends the event index to -o, so this run
  # writes ${localname}_0.png ... ${localname}_$((num-1)).png into png/.
  outdir=png
  mkdir -p "$outdir"
  python draw_wires.py -f "${path}" --first=0 --last=$((num-1)) --tiled --pixelsize=1 --log \
    -o "${outdir}/${localname}.png" --all-apas --vmax 500 --dpi 300 \
    --no-apa-labels "${rest[@]}"
fi


# example is
# export THEFILE=/Volumes/DUNE_data/atmos/atmnu_max_weighted_randompolicy_dune10kt_1x2x6_74574126_693_20231208T025614Z_gen_g4_detsim_hitreco_20260611T202809Z_reco2_event_100.h5
# ./drawmany.sh $THEFILE 10 --peak=400