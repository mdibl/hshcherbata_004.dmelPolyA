#!/usr/bin/env python3
"""Call polyA sites from pooled PASS reads and merge them with the FlyBase catalog.

PASS reads come from the 3REAP BEDs (output/3reap/04_bed/<id>.dedup_R2.sorted.bed, 8 columns,
MAPQ >= 10 already applied). The rule is the same as genome_LAPandPAS_define.R:
  PASS read : nonA (column 8) >= 2
  LAP       : read mapped to '-' -> RNA on '+', LAP = end - 1
              read mapped to '+' -> RNA on '-', LAP = start
LAPs use the same coordinate scale as the catalog positions in the 3REAP assignment step.

Calling:
  1. Pool all samples by chromosome and RNA strand.
  2. Cluster LAP positions: a position within `dist` nt of the previous one joins its cluster.
  3. Site = the position with the most reads in the cluster (ties: lowest coordinate).
  4. Keep clusters with reads in >= `min_samples` samples and >= `min_reads` total reads.
  5. A site within `dist` nt of a catalog site is that catalog site; otherwise it is novel.

Run 1 (no --min-reads): prints how many sites pass at 5 and 10 total reads; writes nothing
  except the cluster cache (output/pas_calls/clusters.tsv).
Run 2 (--min-reads N): writes data/ref/dmel_pAs.merged.tsv = every catalog row + novel sites,
  with a 6th column source (FlyBase / novel). Novel IDs: pA_site_novel_000001, ...

Usage:
  python3 scripts/call_pas.py
  python3 scripts/call_pas.py --min-reads 10
"""
import argparse
import bisect
import csv
import os
import statistics
import sys
from collections import defaultdict

REPORT_THRESHOLDS = (5, 10)


def read_samples(path):
    with open(path) as fh:
        return [r["sample_id"] for r in csv.DictReader(fh, delimiter="\t")]


def pool_lap_counts(sample_ids, bed_dir, min_nonA):
    """{(chrom, strand): {pos: [count per sample]}}, plus PASS reads per sample."""
    n = len(sample_ids)
    counts = defaultdict(dict)
    pass_reads = []
    for i, sid in enumerate(sample_ids):
        path = os.path.join(bed_dir, f"{sid}.dedup_R2.sorted.bed")
        k = 0
        with open(path) as fh:
            for line in fh:
                f = line.rstrip("\n").split("\t")
                if int(f[7]) < min_nonA:
                    continue
                if f[5] == "-":
                    strand, pos = "+", int(f[2]) - 1
                else:
                    strand, pos = "-", int(f[1])
                d = counts[(f[0], strand)]
                c = d.get(pos)
                if c is None:
                    c = d[pos] = [0] * n
                c[i] += 1
                k += 1
        pass_reads.append(k)
        print(f"  {sid}: {k} PASS reads", file=sys.stderr)
    return counts, pass_reads


def cluster(counts, dist, min_samples):
    """Single-linkage clusters per (chrom, strand); keep those with reads in >= min_samples."""
    out = []
    for (chrom, strand), d in sorted(counts.items()):
        positions = sorted(d)
        start = 0
        for j in range(1, len(positions) + 1):
            if j < len(positions) and positions[j] - positions[j - 1] <= dist:
                continue
            members = positions[start:j]
            per_sample = [sum(col) for col in zip(*(d[p] for p in members))]
            n_samples = sum(1 for x in per_sample if x > 0)
            if n_samples >= min_samples:
                site = max(members, key=lambda p: (sum(d[p]), -p))
                out.append((chrom, strand, site, members[0], members[-1],
                            sum(per_sample), n_samples, per_sample))
            start = j
    return out


def write_clusters(path, clusters, sample_ids):
    os.makedirs(os.path.dirname(path) or ".", exist_ok=True)
    with open(path, "w") as fh:
        fh.write("\t".join(["chrom", "strand", "site", "start", "end", "total_reads",
                            "n_samples"] + sample_ids) + "\n")
        for c in clusters:
            fh.write("\t".join(map(str, c[:7] + tuple(c[7]))) + "\n")


def read_clusters(path):
    with open(path) as fh:
        header = fh.readline().rstrip("\n").split("\t")
        sample_ids = header[7:]
        clusters = []
        for line in fh:
            f = line.rstrip("\n").split("\t")
            clusters.append((f[0], f[1], int(f[2]), int(f[3]), int(f[4]), int(f[5]),
                             int(f[6]), [int(x) for x in f[7:]]))
    return clusters, sample_ids


def read_catalog(path):
    """Catalog lines and {(chrom, strand): sorted positions}."""
    lines, pos = [], defaultdict(list)
    with open(path) as fh:
        for line in fh:
            line = line.rstrip("\n")
            lines.append(line)
            f = line.split("\t")
            if len(f) >= 4 and f[2].isdigit():
                pos[(f[1], f[3])].append(int(f[2]))
    for k in pos:
        pos[k].sort()
    return lines, pos


def nearest_catalog(cat_pos, chrom, strand, site, dist):
    """Nearest catalog position within dist nt, or None."""
    p = cat_pos.get((chrom, strand))
    if not p:
        return None
    i = bisect.bisect_left(p, site)
    best = None
    for j in (i - 1, i):
        if 0 <= j < len(p) and abs(p[j] - site) <= dist:
            if best is None or abs(p[j] - site) < abs(best - site):
                best = p[j]
    return best


def report(clusters, cat_pos, dist, thresholds):
    spans = [c[4] - c[3] + 1 for c in clusters]
    if spans:
        spans.sort()
        print(f"clusters with reads in >= min_samples samples: {len(clusters)}")
        print(f"  cluster span (nt): median {statistics.median(spans)}, "
              f"95th pct {spans[int(0.95 * (len(spans) - 1))]}, max {spans[-1]}")
    print("min_total_reads\tsites\tcatalog_sites\tnovel_sites\treads_in_sites")
    for t in thresholds:
        keep = [c for c in clusters if c[5] >= t]
        hits = [nearest_catalog(cat_pos, c[0], c[1], c[2], dist) for c in keep]
        n_cat = len({(c[0], c[1], h) for c, h in zip(keep, hits) if h is not None})
        n_novel = sum(1 for h in hits if h is None)
        print(f"{t}\t{len(keep)}\t{n_cat}\t{n_novel}\t{sum(c[5] for c in keep)}")


def main():
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("--samples", default="data/samples.tsv")
    ap.add_argument("--bed-dir", default="output/3reap/04_bed")
    ap.add_argument("--run-summary", default="output/3reap/run_summary.tsv")
    ap.add_argument("--catalog", default="data/ref/dmel_pAs.tsv")
    ap.add_argument("--out", default="data/ref/dmel_pAs.merged.tsv")
    ap.add_argument("--clusters", default="output/pas_calls/clusters.tsv",
                    help="cluster cache: written on the first run, reused afterwards")
    ap.add_argument("--rebuild", action="store_true", help="recompute the cluster cache")
    ap.add_argument("--min-reads", type=int, help="minimum total reads per site (pooled)")
    ap.add_argument("--min-samples", type=int, default=2)
    ap.add_argument("--min-nonA", type=int, default=2)
    ap.add_argument("--dist", type=int, default=24)
    args = ap.parse_args()

    sample_ids = read_samples(args.samples)

    if os.path.exists(args.clusters) and not args.rebuild:
        print(f"reading cluster cache {args.clusters}", file=sys.stderr)
        clusters, cached_ids = read_clusters(args.clusters)
        if cached_ids != sample_ids:
            sys.exit("cluster cache samples differ from the sample sheet; rerun with --rebuild")
    else:
        print("pooling PASS reads from BEDs...", file=sys.stderr)
        counts, pass_reads = pool_lap_counts(sample_ids, args.bed_dir, args.min_nonA)

        # Check against the 3REAP per-sample PASS counts
        if os.path.exists(args.run_summary):
            with open(args.run_summary) as fh:
                rs = {r["sample_id"]: r["pass_reads"] for r in csv.DictReader(fh, delimiter="\t")}
            bad = [(s, k, rs.get(s)) for s, k in zip(sample_ids, pass_reads) if str(k) != rs.get(s)]
            for s, k, v in bad:
                print(f"WARNING: {s}: {k} PASS reads here vs {v} in {args.run_summary}", file=sys.stderr)
            if not bad:
                print("PASS reads per sample match run_summary.tsv", file=sys.stderr)

        clusters = cluster(counts, args.dist, args.min_samples)
        del counts
        write_clusters(args.clusters, clusters, sample_ids)
        print(f"wrote {args.clusters}", file=sys.stderr)

    cat_lines, cat_pos = read_catalog(args.catalog)
    thresholds = REPORT_THRESHOLDS + ((args.min_reads,) if args.min_reads and
                                      args.min_reads not in REPORT_THRESHOLDS else ())
    report(clusters, cat_pos, args.dist, thresholds)

    if args.min_reads is None:
        print("\nno --min-reads given: nothing written. Rerun with --min-reads N.")
        return

    novel = sorted((c[0], c[2], c[1]) for c in clusters
                   if c[5] >= args.min_reads
                   and nearest_catalog(cat_pos, c[0], c[1], c[2], args.dist) is None)
    with open(args.out, "w") as fh:
        for line in cat_lines:
            fh.write(f"{line}\tFlyBase\n")
        for i, (chrom, site, strand) in enumerate(novel, 1):
            fh.write(f"{chrom}:{site}:{strand}\t{chrom}\t{site}\t{strand}\t"
                     f"pA_site_novel_{i:06d}\tnovel\n")
    print(f"\nwrote {args.out}: {len(cat_lines)} FlyBase + {len(novel)} novel sites "
          f"(min_reads={args.min_reads}, min_samples={args.min_samples}, dist={args.dist})")


if __name__ == "__main__":
    main()
