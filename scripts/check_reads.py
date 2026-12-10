#!/usr/bin/env python3
"""Inspect raw 3'READS / 3'READS+ read structure (no trimming, no alignment).

For each requested sample, read the first N reads of its FASTQ and print:
  1. read length distribution
  2. % reads containing the adapter (exact match) and its start positions
  3. base composition at positions 1-10, 4-mer diversity at positions 1-4
  4. A-run length immediately before the adapter (or at the 3' end if no adapter)
  5. % reads starting with >=2 T's at position 1 and after skipping the first 4 nt

Usage:
  python3 scripts/check_reads.py --samples data/samples.tsv \
      --ids WT_Body_R1 WT_Body_R3 --n 100000 > output/check_reads/read_structure.txt
"""
import argparse
import csv
import gzip
import statistics
import sys
from collections import Counter

SKIP5 = 4        # nt treated as the putative random 5' prefix
NPOS = 10        # positions shown in the composition table
RUN_CAP = 10     # run lengths >= RUN_CAP are pooled


def read_fastq(path, n):
    opener = gzip.open if path.endswith(".gz") else open
    with opener(path, "rt") as fh:
        k = 0
        while k < n:
            header = fh.readline()
            if not header:
                break
            seq = fh.readline().strip()
            fh.readline()
            fh.readline()
            k += 1
            yield seq


def run_len(s, base, from_end=False):
    """Length of the run of `base` at the start (or end) of s."""
    it = reversed(s) if from_end else s
    r = 0
    for c in it:
        if c != base:
            break
        r += 1
    return r


def pct(a, b):
    return 100.0 * a / b if b else 0.0


def print_dist(title, counter, total):
    print(f"  {title}")
    for k in sorted(counter):
        label = f">={RUN_CAP}" if k == RUN_CAP else str(k)
        print(f"    {label:>5}\t{counter[k]:>8}\t{pct(counter[k], total):6.2f}%")


def analyze(sample_id, path, n, adapter):
    lengths = Counter()
    adapt_pos = Counter()
    comp = [Counter() for _ in range(NPOS)]
    kmers = Counter()
    a_with, a_without = Counter(), Counter()
    t_raw, t_skip = Counter(), Counter()
    total = 0

    for seq in read_fastq(path, n):
        total += 1
        lengths[len(seq)] += 1
        for i in range(min(NPOS, len(seq))):
            comp[i][seq[i]] += 1
        if len(seq) >= SKIP5:
            kmers[seq[:SKIP5]] += 1

        p = seq.find(adapter)
        if p >= 0:
            adapt_pos[p] += 1
            a_with[min(run_len(seq[:p], "A", from_end=True), RUN_CAP)] += 1
        else:
            a_without[min(run_len(seq, "A", from_end=True), RUN_CAP)] += 1

        t_raw[min(run_len(seq, "T"), RUN_CAP)] += 1
        t_skip[min(run_len(seq[SKIP5:], "T"), RUN_CAP)] += 1

    print(f"=== {sample_id}  ({path}) ===")
    print(f"reads examined: {total}")
    if total == 0:
        print()
        return

    print("\n[1] Read length distribution (length\tcount\t%)")
    for L in sorted(lengths):
        print(f"    {L:>5}\t{lengths[L]:>8}\t{pct(lengths[L], total):6.2f}%")

    n_ad = sum(adapt_pos.values())
    print(f"\n[2] Adapter {adapter}: {n_ad} reads ({pct(n_ad, total):.2f}%) contain it")
    if n_ad:
        positions = list(adapt_pos.elements())
        mode = adapt_pos.most_common(1)[0]
        print(f"    start position (0-based) median={statistics.median(positions)} "
              f"mode={mode[0]} ({pct(mode[1], n_ad):.2f}% of adapter reads)")
        print("    start position\tcount\t% of adapter reads")
        for q in sorted(adapt_pos):
            print(f"    {q:>5}\t{adapt_pos[q]:>8}\t{pct(adapt_pos[q], n_ad):6.2f}%")

    print(f"\n[3] Base composition, positions 1-{NPOS} (% A C G T N)")
    for i, c in enumerate(comp):
        tot = sum(c.values())
        vals = "  ".join(f"{b}={pct(c[b], tot):5.1f}" for b in "ACGTN")
        print(f"    pos {i + 1:>2}: {vals}")
    n_k = sum(kmers.values())
    print(f"    distinct {SKIP5}-mers at positions 1-{SKIP5}: {len(kmers)} of {4 ** SKIP5}")
    print(f"    top 10 {SKIP5}-mers:")
    for k, v in kmers.most_common(10):
        print(f"      {k}\t{v:>8}\t{pct(v, n_k):6.2f}%")

    print("\n[4] A-run immediately before adapter (adapter reads) / at 3' end (no-adapter reads)")
    for label, cnt in (("adapter reads", a_with), ("no-adapter reads", a_without)):
        tot = sum(cnt.values())
        ge2 = sum(v for k, v in cnt.items() if k >= 2)
        print(f"  {label}: n={tot}; >=2 A's: {ge2} ({pct(ge2, tot):.2f}% of group, "
              f"{pct(ge2, total):.2f}% of all reads)")
        if tot:
            print_dist("A-run length\tcount\t% of group", cnt, tot)
    ge2_all = sum(v for k, v in a_with.items() if k >= 2) + \
        sum(v for k, v in a_without.items() if k >= 2)
    print(f"  all reads with >=2 A's before adapter or at 3' end: {ge2_all} "
          f"({pct(ge2_all, total):.2f}%)")

    print("\n[5] Leading T-run")
    for label, cnt in (("from position 1", t_raw),
                       (f"after skipping first {SKIP5} nt", t_skip)):
        ge2 = sum(v for k, v in cnt.items() if k >= 2)
        print(f"  {label}: >=2 T's: {ge2} ({pct(ge2, total):.2f}%)")
        print_dist("T-run length\tcount\t%", cnt, total)
    print()


def main():
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("--samples", default="data/samples.tsv")
    ap.add_argument("--ids", nargs="+", default=["WT_Body_R1", "WT_Body_R3"])
    ap.add_argument("--n", type=int, default=100000)
    ap.add_argument("--adapter", default="TGGAATT")
    args = ap.parse_args()

    with open(args.samples) as fh:
        rows = {r["sample_id"]: r for r in csv.DictReader(fh, delimiter="\t")}
    missing = [i for i in args.ids if i not in rows]
    if missing:
        sys.exit(f"sample_id(s) not in {args.samples}: {', '.join(missing)}")

    print(f"# check_reads.py  n={args.n}  adapter={args.adapter}")
    for sid in args.ids:
        r = rows[sid]
        print(f"# {sid}: run={r['run']} protocol={r['protocol']} "
              f"read_length={r['read_length']}")
    print()
    for sid in args.ids:
        analyze(sid, rows[sid]["fastq_path"], args.n, args.adapter)


if __name__ == "__main__":
    main()
