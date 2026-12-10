#!/usr/bin/env python3
"""Per-sample 3-REAP read summary next to Liu et al. 2017 Table S1 PASS read counts.

Reads, for each sample in data/samples.tsv:
  output/3reap/<id>/01_trim/raw_read_count.txt
  output/3reap/<id>/05_LAP_PAS/<id>_stats.csv
and writes output/3reap/run_summary.tsv. Samples not yet run get NA.

Usage: python3 scripts/summarize_3reap.py [--samples data/samples.tsv]
           [--work output/3reap] [--out output/3reap/run_summary.tsv] [--dist 24]
"""
import argparse
import csv
import os

# Liu et al. 2017 Table S1 PASS reads (millions), keyed by sample_id
LIU_PASS_M = {
    "WT_Body_R1": 7.1, "WT_Head_R1": 3.8, "WT_Body_R2": 2.2, "WT_Head_R2": 2.5,
    "WT_Head_R3": 7.9, "WT_Head_R4": 6.3, "MUT_Head_R1": 7.6, "MUT_Head_R2": 8.7,
    "WT_Body_R3": 8.6, "WT_Body_R4": 8.5, "MUT_Body_R1": 6.1, "MUT_Body_R2": 9.1,
}

COLUMNS = ["sample_id", "run", "protocol", "total_reads", "mapped_mapq10",
           "pass_reads", "pass_assigned", "pass_unassigned", "liu_tableS1_pass_reads"]


def read_stats(path):
    """genome_LAPandPAS_define.R <sample>_stats.csv -> {row name: value}."""
    with open(path) as fh:
        rows = list(csv.reader(fh))
    return {r[0]: float(r[1]) for r in rows[1:] if len(r) >= 2}


def main():
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("--samples", default="data/samples.tsv")
    ap.add_argument("--work", default="output/3reap")
    ap.add_argument("--out", default="output/3reap/run_summary.tsv")
    ap.add_argument("--dist", type=int, default=24, help="lap_dist used in the workflow")
    args = ap.parse_args()

    with open(args.samples) as fh:
        samples = list(csv.DictReader(fh, delimiter="\t"))

    out_rows = []
    for s in samples:
        sid = s["sample_id"]
        row = {c: "NA" for c in COLUMNS}
        row.update(sample_id=sid, run=s["run"], protocol=s["protocol"])
        liu = LIU_PASS_M.get(sid)
        if liu is not None:
            row["liu_tableS1_pass_reads"] = str(int(round(liu * 1e6)))

        count_file = os.path.join(args.work, sid, "01_trim", "raw_read_count.txt")
        if os.path.exists(count_file):
            with open(count_file) as fh:
                row["total_reads"] = str(int(float(fh.read().strip())))

        stats_file = os.path.join(args.work, sid, "05_LAP_PAS", f"{sid}_stats.csv")
        if os.path.exists(stats_file):
            st = read_stats(stats_file)
            mapped = int(st["mapped_reads"])      # BED rows: mapped, MAPQ >= 10
            passed = int(st["LAP_reads"])          # >= 2 non-genomic A's
            assigned = int(st[f"LAP_f{args.dist}"])  # PASS reads within dist of a catalog PAS
            row.update(mapped_mapq10=str(mapped), pass_reads=str(passed),
                       pass_assigned=str(assigned),
                       pass_unassigned=str(passed - assigned))
        out_rows.append(row)

    os.makedirs(os.path.dirname(args.out) or ".", exist_ok=True)
    with open(args.out, "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=COLUMNS, delimiter="\t", lineterminator="\n")
        w.writeheader()
        w.writerows(out_rows)
    print(f"wrote {args.out} ({len(out_rows)} samples)")


if __name__ == "__main__":
    main()
