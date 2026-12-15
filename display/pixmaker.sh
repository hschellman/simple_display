#!/bin/bash
# modified using Claude Code with claude-opus-4-8 by H. Schellman on 2026-12-15 at 03:43 UTC
num=$1
if [ -z "$num" ]; then
  echo "Usage: $0 <num>"
fi
# NOTE: {0..$num} does NOT work -- brace expansion happens before $num is
# substituted, so it stays the literal string "{0..$num}". Use an arithmetic
# loop (or: for event in $(seq 0 "$num")).
for ((event = 0; event <= num; event++)); do
  echo "Processing event $event"
  python draw_wires.py -f /Volumes/DUNE_data/event$event.npy --tiled --pixelsize=1 --log -o test$event.png --apas 3,5,7,9 --vmax 500 --show_int --dpi 300 --no-apa-labels
  # Add your processing commands here
done
