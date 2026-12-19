#!/bin/bash
# modified using Claude Code with claude-opus-4-8 by H. Schellman on 2026-12-17 at 00:07 UTC
# modified using Claude Code with claude-opus-4-8 by H. Schellman on 2026-12-19 at 01:50 UTC
#
# Render events from a MULTI-EVENT combined .h5 (the new /run/event/... bundle,
# plain .h5 -- compression is internal, there is no .gz to unpack and no parallel
# _truth_N.h5). One image per event via draw_wires.py --event <i>.
file=$1
num=$2
if [ -z "$file" ]; then
  echo "Usage: $0 <multi-event .h5> <num|all> [extra draw_wires flags]"
  echo "  <num>  how many events to render (0..num-1), or 'all' for every event."
  echo "  extra args after <num> pass straight to draw_wires.py, e.g. --show_int"
  echo "  (also list the intermediate particles) or --show_genie (partons/pseudo)."
  echo "  e.g. ./realmaker.sh /Volumes/DUNE_data/atmos/atmnu_..._event_100.h5 all"
  echo "       ./realmaker.sh /Volumes/DUNE_data/atmos/atmnu_..._event_100.h5 10 --show_int"
  exit 1
fi
# any args after <num> are passed straight to draw_wires.py (e.g. --show_int)
extra="${@:3}"
# output goes to png/ -- create it if it isn't there yet (no-op if it exists)
outdir=png
mkdir -p "$outdir"

localname=$(basename "$file" .h5)
# how many events the file actually holds (reads the /run/event group list only,
# no wire arrays). 'all' or an over-count is clamped to this.
navail=$(python -c "import readh5; print(len(readh5.event_pairs('$file')))")
if [ -z "$navail" ]; then
  echo "error: could not read events from $file"; exit 1
fi
if [ -z "$num" ] || [ "$num" = "all" ] || [ "$num" -gt "$navail" ] 2>/dev/null; then
  num=$navail
fi
echo "rendering $num of $navail events from $(basename "$file")"

# --- optional truth-table flags (via $extra, see the Usage block) -------------
#   --show_int    ALSO show the INTERMEDIATE STATES in the truth table, in
#                 parentheses -- the resonances (rho, Delta, Sigma*, N*...) and
#                 FSI-absorbed hadrons that stay inside the nucleus.
#   --show_genie  with --show_int, also add the bare partons (quarks, diquarks,
#                 strings) and GENIE pseudo-particles.
# Default (no extra flag): only the initial state (beam nu + target) and the
# Geant4-tracked final state are listed.
for ((event = 0; event < num; event++)); do
  echo "Processing event $event"
  python draw_wires.py -f "$file" --event "$event" --tiled --pixelsize=1 --log \
    -o "${outdir}/${localname}_${event}.png" --all-apas --vmax 500 --dpi 300 \
    --no-apa-labels ${extra}
done
