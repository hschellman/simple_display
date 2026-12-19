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
for ((event = 0; event < num; event++)); do
  echo "Processing event $event"
    # draw_wires.py reads the event directly, gz and all, and the panels view
    # now prints run/event (from the combined file's info/info, else a parallel
    # or legacy truth h5, else the file name). Prefer the newer combined
    # _event_N.h5.gz; fall back to the legacy .npy.gz + its parallel _truth_N.h5.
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
    python draw_wires.py -f "${src}" ${truthflag} --views=U,V,X --panels --pixelsize=1 --log -o ${outdir}/${localname}_${event}_views.png --all-apas --vmax 500 --dpi 300  ${extra}
done

# example is
# ./realmaker.sh /Volumes/DUNE_data/atmos/atmnu_..._reco2 10
# ./realmaker.sh /Volumes/DUNE_data/atmos/atmnu_..._reco2 10 --show_int
