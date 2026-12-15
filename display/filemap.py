#!/usr/bin/env python
# modified using Claude Code with claude-opus-4-8 by H. Schellman on 2026-12-14 at 21:08 UTC
"""
Event index for a TP ntuple -- Python port of online-pointing-utils FileMap.

The triggerana 'tps' tree stores one row per trigger primitive, with the TPs of
each event in a contiguous block of entries. FileMap scans the run/event columns
once and records, per event, the [lo, hi] inclusive entry range of its block:

    event_key = run * kRunOffset + event   ->   (lo, hi)

so any event's TPs can be read (or sliced out of loaded arrays) directly instead
of rescanning the whole tree (the C++ version cites ~1200x speedups). A
contiguity guard flags events whose entries are split by other events, because
then a single [lo, hi] range cannot cover them all.

Ported from src/inputs/FileMap.{h,cpp}; same key scheme and semantics, plus a
vectorized builder and a CLI to list / step through events.
"""

import argparse
import numpy as np

kRunOffset = 10_000_000  # must match FileMap::kRunOffset (C++)


def make_event_key(event, run):
    """event_key = run * kRunOffset + event (accepts scalars or arrays)."""
    return np.asarray(run, dtype=np.int64) * kRunOffset + np.asarray(event, np.int64)


def event_from_key(event_key):
    return int(event_key) % kRunOffset


def run_from_key(event_key):
    return int(event_key) // kRunOffset


class FileMap:
    """Maps event_key -> (lo, hi) inclusive entry range in the tree."""

    def __init__(self):
        self.lo = {}           # event_key -> first entry index of its block
        self.hi = {}           # event_key -> last entry index of its block
        self.noncontiguous = []  # event_keys whose blocks were split

    # ---- building -------------------------------------------------------
    def generate(self, run, event, fullcount=0, check_contiguity=True):
        """Build the map from equal-length run/event arrays (one per TP entry).

        fullcount > 0 keeps only the first `fullcount` event blocks.
        Returns the number of event blocks recorded. Mirrors FileMap::generate:
        for a re-appearing (non-contiguous) event, lo/hi point to its LAST block.
        """
        run = np.asarray(run)
        event = np.asarray(event)
        n = run.size
        self.lo.clear(); self.hi.clear(); self.noncontiguous = []
        if n == 0:
            return 0

        key = make_event_key(event, run)
        # block boundaries: a new block starts at 0 and wherever the key changes
        start = np.empty(n, bool)
        start[0] = True
        np.not_equal(key[1:], key[:-1], out=start[1:])
        starts = np.nonzero(start)[0]
        ends = np.append(starts[1:] - 1, n - 1)        # inclusive block ends

        if fullcount > 0:
            starts, ends = starts[:fullcount], ends[:fullcount]

        seen = set()
        for s, e in zip(starts.tolist(), ends.tolist()):
            k = int(key[s])
            if check_contiguity and k in seen:
                self.noncontiguous.append(k)
            self.lo[k] = s      # overwrite -> last block wins (as in C++)
            self.hi[k] = e
            seen.add(k)
        return len(self.lo)

    @classmethod
    def from_tree(cls, path, tree="tps", fullcount=0, check_contiguity=True):
        """Build a FileMap by reading run/event from a ROOT file via RDataFrame."""
        import ROOT
        cols = ROOT.RDataFrame(tree, path).AsNumpy(["run", "event"])
        fm = cls()
        fm.generate(cols["run"], cols["event"], fullcount, check_contiguity)
        return fm

    # ---- querying -------------------------------------------------------
    def keys(self):
        """Event keys in tree order (by first entry)."""
        return sorted(self.lo, key=lambda k: self.lo[k])

    def events(self):
        """List of (run, event, lo, hi, n_tp) in tree order."""
        out = []
        for k in self.keys():
            lo, hi = self.lo[k], self.hi[k]
            out.append((run_from_key(k), event_from_key(k), lo, hi, hi - lo + 1))
        return out

    def range(self, event, run):
        """(lo, hi) inclusive entry range for (event, run). KeyError if absent."""
        k = int(make_event_key(event, run))
        return self.lo[k], self.hi[k]

    def slice(self, event, run):
        """Python slice lo:hi+1 for (event, run), to index loaded arrays."""
        lo, hi = self.range(event, run)
        return slice(lo, hi + 1)

    def __len__(self):
        return len(self.lo)

    def __iter__(self):
        """Step through events as (run, event, lo, hi) in tree order."""
        for k in self.keys():
            yield run_from_key(k), event_from_key(k), self.lo[k], self.hi[k]


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("-i", "--input", required=True, help="ROOT TP ntuple")
    p.add_argument("--tree", default="tps")
    p.add_argument("--limit", type=int, default=0,
                   help="only map the first N event blocks (0 = all)")
    p.add_argument("--list", type=int, default=20,
                   help="print the first N events (−1 for all; default 20)")
    p.add_argument("--save", default=None,
                   help="write the event table to this .npz/.csv")
    args = p.parse_args()

    fm = FileMap.from_tree(args.input, tree=args.tree, fullcount=args.limit)
    evs = fm.events()
    print("mapped {} events".format(len(evs)))
    runs = sorted(set(e[0] for e in evs))
    ntp = np.array([e[4] for e in evs])
    print("runs: {}".format(runs))
    print("TPs/event: min={} max={} mean={:.0f} total={}".format(
        ntp.min(), ntp.max(), ntp.mean(), ntp.sum()))
    if fm.noncontiguous:
        print("WARNING: {} non-contiguous event(s); their ranges are incomplete"
              .format(len(fm.noncontiguous)))

    nshow = len(evs) if args.list < 0 else min(args.list, len(evs))
    if nshow:
        print("\n{:>6} {:>8} {:>10} {:>10} {:>8}".format(
            "run", "event", "lo", "hi", "n_tp"))
        for run, ev, lo, hi, n in evs[:nshow]:
            print("{:6d} {:8d} {:10d} {:10d} {:8d}".format(run, ev, lo, hi, n))
        if nshow < len(evs):
            print("... ({} more)".format(len(evs) - nshow))

    if args.save:
        arr = np.array(evs, dtype=np.int64)
        if args.save.endswith(".csv"):
            np.savetxt(args.save, arr, fmt="%d",
                       header="run,event,lo,hi,n_tp", delimiter=",", comments="")
        else:
            np.savez(args.save, run=arr[:, 0], event=arr[:, 1],
                     lo=arr[:, 2], hi=arr[:, 3], n_tp=arr[:, 4])
        print("saved event table ->", args.save)


if __name__ == "__main__":
    main()
