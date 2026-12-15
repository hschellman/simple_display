#!/bin/bash
# modified using Claude Code with claude-opus-4-8 by H. Schellman on 2026-12-15 at 03:43 UTC
path=$1
num=$2
if [ -z "$num" ]; then
  echo "Usage: $0 <path> <num>"
fi
# NOTE: {0..$num} does NOT work -- brace expansion happens before $num is
# substituted, so it stays the literal string "{0..$num}". Use an arithmetic
# loop (or: for event in $(seq 0 "$num")).
for ((event = 0; event < num; event++)); do
  echo "Processing event $event"
    gunzip -c ${path}_event_${event}.npy.gz > tmp.npy
    #python draw_wires.py -f tmp.npy --truth ${path}_truth_${event}.h5 --tiled --pixelsize=1 --log -o test${event}.png --
    python draw_wires.py -f tmp.npy --truth ${path}_truth_${event}.h5 --tiled --pixelsize=1 --log -o test${event}.png --apas 3,5,7,9 --vmax 500 --show_int --dpi 300 --no-apa-labels
    rm tmp.npy
  # Add your processing commands here
done
