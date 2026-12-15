#!/usr/bin/env python3
"""PAS count table from the merged-catalog 3-REAP rerun, and PASS-read assignment before vs after.

Inputs:
  output/3reap_merged/05_LAP_PAS/PAS_quant/cluster.all.reads.csv   (merged-catalog counts)
  output/3reap/05_LAP_PAS/<id>_stats.csv                           (FlyBase catalog only)
  output/3reap_merged/05_LAP_PAS/<id>_stats.csv                    (merged catalog)
Outputs:
  output/counts/pas_counts.tsv                rows = PAS_ID, columns = sample_id, raw counts
                                              (sites with >= 1 read in any sample, as in 3-REAP)
  output/counts/assignment_before_after.tsv   % of PASS reads assigned, per sample

Usage: python3 scripts/make_pas_counts.py
"""
import argparse
import csv
import os
import sys


def read_stats(path):
    with open(path) as fh:
        rows = list(csv.reader(fh))
    return {r[0]: float(r[1]) for r in rows[1:] if len(r) >= 2}


def main():
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("--samples", default="data/samples.tsv")
    ap.add_argument("--before", default="output/3reap/05_LAP_PAS")
    ap.add_argument("--after", default="output/3reap_merged/05_LAP_PAS")
    ap.add_argument("--outdir", default="output/counts")
    ap.add_argument("--dist", type=int, default=24)
    args = ap.parse_args()

    with open(args.samples) as fh:
        sample_ids = [r["sample_id"] for r in csv.DictReader(fh, delimiter="\t")]
    os.makedirs(args.outdir, exist_ok=True)

    # Count table: reorder columns to the sample sheet, CSV -> TSV
    combined = os.path.join(args.after, "PAS_quant", "cluster.all.reads.csv")
    with open(combined) as fh:
        reader = csv.reader(fh)
        header = next(reader)
        missing = [s for s in sample_ids if s not in header]
        if missing:
            sys.exit(f"samples missing from {combined}: {', '.join(missing)}")
        idx = [header.index(s) for s in sample_ids]
        out_counts = os.path.join(args.outdir, "pas_counts.tsv")
        n = 0
        with open(out_counts, "w") as out:
            out.write("\t".join(["PAS_ID"] + sample_ids) + "\n")
            for row in reader:
                out.write("\t".join([row[0]] + [str(int(float(row[i]))) for i in idx]) + "\n")
                n += 1
    print(f"wrote {out_counts}: {n} PAS x {len(sample_ids)} samples")

    # Assignment before vs after
    key = f"LAP_f{args.dist}"
    out_assign = os.path.join(args.outdir, "assignment_before_after.tsv")
    cols = ["sample_id", "pass_reads", "assigned_before", "pct_before",
            "assigned_after", "pct_after", "pct_change"]
    lines = []
    for s in sample_ids:
        b = read_stats(os.path.join(args.before, f"{s}_stats.csv"))
        a = read_stats(os.path.join(args.after, f"{s}_stats.csv"))
        if int(a["LAP_reads"]) != int(b["LAP_reads"]):
            print(f"WARNING: {s}: PASS reads differ before ({int(b['LAP_reads'])}) "
                  f"and after ({int(a['LAP_reads'])})", file=sys.stderr)
        p = int(b["LAP_reads"])
        pb, pa = 100 * b[key] / p, 100 * a[key] / p
        lines.append([s, p, int(b[key]), f"{pb:.2f}", int(a[key]), f"{pa:.2f}", f"{pa - pb:+.2f}"])
    with open(out_assign, "w") as out:
        out.write("\t".join(cols) + "\n")
        for l in lines:
            out.write("\t".join(map(str, l)) + "\n")
    print(f"wrote {out_assign}\n")
    widths = [max(len(str(x)) for x in col) for col in zip(cols, *lines)]
    for l in [cols] + lines:
        print("  ".join(str(x).rjust(w) for x, w in zip(l, widths)))


if __name__ == "__main__":
    main()
