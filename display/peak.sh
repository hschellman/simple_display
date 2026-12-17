#!/bin/bash
# modified using Claude Code with claude-opus-4-8 by H. Schellman on 2026-12-17 at 00:07 UTC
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
    gunzip -c ${path}_event_${event}.npy.gz > ${localname}_event_${event}_tmp.npy
    cp ${path}_truth_${event}.h5 ${localname}_truth_${event}_tmp.h5
    # --- optional truth-table flags: append them after <num> and they flow in
    #     here via $extra (see the Usage block above) -------------------------
    #   --show_int    ALSO show the INTERMEDIATE STATES in the truth table, in
    #                 parentheses -- the resonances (rho, Delta, Sigma*, N*...)
    #                 and FSI-absorbed hadrons that stay inside the nucleus.
    #   --show_genie  with --show_int, also add the bare partons (quarks,
    #                 diquarks, strings) and GENIE pseudo-particles.
    # Default (no extra flag): only the initial state (beam nu + target) and the
    # Geant4-tracked final state are listed.
     
    python draw_wires.py -f ${localname}_event_${event}_tmp.npy --truth=${localname}_truth_${event}_tmp.h5  --tiled --pixelsize=1 --log -o ${outdir}/${localname}_${event}_peak.png --all-apas --vmax 500 --dpi 300 --no-apa-labels  ${extra}
    rm ${localname}_event_${event}_tmp.npy
    rm ${localname}_truth_${event}_tmp.h5
done

# example is
# ./realmaker.sh /Volumes/DUNE_data/atmos/atmnu_..._reco2 10
# ./realmaker.sh /Volumes/DUNE_data/atmos/atmnu_..._reco2 10 --show_int
