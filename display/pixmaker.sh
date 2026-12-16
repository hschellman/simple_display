#!/bin/bash
# modified using Claude Code with claude-opus-4-8 by H. Schellman on 2026-12-16 at 21:28 UTC
path=$1
num=$2
if [ -z "$num" ]; then
  echo "Usage: $0 <path> <num>"
  exit 1
fi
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
    python draw_wires.py -f ${localname}_event_${event}_tmp.npy --truth=${localname}_truth_${event}_tmp.h5 --tiled --pixelsize=1 --log -o ${outdir}/${localname}_${event}.png --apas 3,5,7,9 --vmax 500 --show_int --dpi 300 --no-apa-labels
    rm ${localname}_event_${event}_tmp.npy
    rm ${localname}_truth_${event}_tmp.h5
done

# example is 
# ./pixmaker.sh /Volumes/DUNE_data/reco_particles5GeV_10 10