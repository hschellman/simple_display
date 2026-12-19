#!/bin/bash
# modified using Claude Code with claude-opus-4-8 by H. Schellman on 2026-12-18 at 20:42 UTC
# modified using Claude Code with claude-opus-4-8 by H. Schellman on 2026-12-19 at 17:31 UTC
# --- DEPRECATION NOTICE (single-event-per-file driver) ----------------------
echo >&2 "------------------------------------------------------------------"
echo >&2 "DEPRECATED: $(basename "$0") uses the OLD one-event-per-file format."
echo >&2 "  Prefer a multi-event .h5:  ./drawmany.sh <file.h5> <num>, or"
echo >&2 "  draw_wires.py -f <file.h5> --first I --last J  (loop in one run)."
echo >&2 "  It still runs for now, but will be removed."
echo >&2 "------------------------------------------------------------------"
path=$1
num=$2
if [ -z "$num" ]; then
  echo "Usage: $0 <path> <num> [extra draw_wires flags]"
  echo "  e.g. add --show_int to also list the intermediate (parenthesised)"
  echo "  particles, or --show_genie for partons/pseudo too (default: off)."
  exit 1
fi
# any args after <num> are passed straight to draw_wires.py (e.g. --show_int)
extra="${@:3}"
# output goes to png/ -- create it if it isn't there yet (no-op if it exists)
outdir=png
mkdir -p "$outdir"

localname=$(basename "$path")
# NOTE: {0..$num} does NOT work -- brace expansion happens before $num is
# substituted, so it stays the literal string "{0..$num}". Use an arithmetic
# loop (or: for event in $(seq 0 "$num")).
# --- optional truth-table flags: append them after <num> and they flow in
#     here via $extra (see the Usage block above) -----------------------------
#   --show_int    ALSO show the INTERMEDIATE STATES in the truth table, in
#                 parentheses -- the resonances (rho, Delta, Sigma*, N*...)
#                 and FSI-absorbed hadrons that stay inside the nucleus.
#   --show_genie  with --show_int, also add the bare partons (quarks,
#                 diquarks, strings) and GENIE pseudo-particles.
# Default (no extra flag): only the initial state (beam nu + target) and the
# Geant4-tracked final state are listed.
for ((event = 0; event < num; event++)); do
  echo "Processing event $event"
    # draw_wires.py now reads the event directly, gz and all. Prefer the newer
    # combined .h5.gz (wires + generator/largeant/info truth in one file); fall
    # back to the legacy .npy.gz, whose truth is the parallel _truth_N.h5. No
    # local decompress / copy and no temp files to clean up either way.
    truthflag=""
    if [ -f ${path}_event_${event}.h5.gz ]; then
        src=${path}_event_${event}.h5.gz
    elif [ -f ${path}_event_${event}.npy.gz ]; then
        src=${path}_event_${event}.npy.gz
        [ -f ${path}_truth_${event}.h5 ] && truthflag="--truth=${path}_truth_${event}.h5"
    else
        echo "  no _event_${event}.h5.gz or .npy.gz under ${path} -- skipping"
        continue
    fi
    python draw_wires.py -f "${src}" ${truthflag} --tiled --pixelsize=1 --log -o ${outdir}/${localname}_${event}.png --apas 3,5,7,9 --vmax 500 --dpi 300 --no-apa-labels ${extra}
done

# example is
# ./pixmaker.sh /Volumes/DUNE_data/reco_particles5GeV_10 10
# ./pixmaker.sh /Volumes/DUNE_data/reco_particles5GeV_10 10 --show_int