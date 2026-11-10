#!/usr/bin/env python3
"""Build a PolyA_DB-style (hg38.PAS.main.tsv) PAS table for D. melanogaster.

Follows PolyA_DB v4 (Wang et al., NAR 2025, doi:10.1093/nar/gkaf1212) logic:
  * one representative transcript per gene (largest genomic span > mRNA over
    other types > longest exonic length > most exons > lowest FBtr ID)
  * coding genes:      5'UTR / CDS / 3'UTR / Intron
  * non-coding genes:  Single exon / 5'-most exon / Internal exon / 3'-most exon / Intron
  * within gene span but outside the representative transcript: Upstream / Downstream
  * pseudogenes:       Pseudogene
  * outside every gene span: Intergenic (gene = nearest same-strand gene whose
    3' end lies upstream of the PAS within INTERGENIC_WINDOW nt, else NA)
  * a PAS overlapping several genes gets one row per gene

Usage: python3 make_dmel_PAS_main.py [pas.tsv] [annotation.gff] [out.tsv]
"""
import bisect
import sys
from collections import defaultdict

PAS_FILE = sys.argv[1] if len(sys.argv) > 1 else "dmel_pAs.tsv"
GFF_FILE = sys.argv[2] if len(sys.argv) > 2 else "dmel-all-r6.69.gff"
OUT_FILE = sys.argv[3] if len(sys.argv) > 3 else "dmel.PAS.main.tsv"
INTERGENIC_WINDOW = 5000

TX_TYPES = {"mRNA", "ncRNA", "pseudogene", "pre_miRNA", "tRNA",
            "snoRNA", "snRNA", "rRNA", "lncRNA", "miRNA"}
SUB_TYPES = {"exon": "exon", "CDS": "cds",
             "five_prime_UTR": "utr5", "three_prime_UTR": "utr3"}


def attrs(s):
    d = {}
    for kv in s.strip().split(";"):
        if "=" in kv:
            k, v = kv.split("=", 1)
            d[k] = v
    return d


# ---------------------------------------------------------------- parse GFF
genes = {}                       # FBgn -> dict
tx = {}                          # FBtr -> dict
pending_tx = []                  # (fields, attrs) whose parent may be a gene
subfeat = defaultdict(lambda: defaultdict(list))  # FBtr -> kind -> [(s,e)]

with open(GFF_FILE) as fh:
    for line in fh:
        if line.startswith("##FASTA"):
            break
        if line[0] == "#" or "\tFlyBase\t" not in line:
            continue
        f = line.rstrip("\n").split("\t")
        if len(f) < 9 or f[1] != "FlyBase":
            continue
        ftype = f[2]
        if ftype == "gene":
            a = attrs(f[8])
            genes[a["ID"]] = dict(id=a["ID"], name=a.get("Name", a["ID"]),
                                  chr=f[0], strand=f[6],
                                  start=int(f[3]), end=int(f[4]), tx=[])
        elif ftype in TX_TYPES:
            a = attrs(f[8])
            if "Parent" in a:          # mature miRNAs use Derives_from -> skipped
                pending_tx.append((f, a))
        elif ftype in SUB_TYPES:
            a = attrs(f[8])
            kind = SUB_TYPES[ftype]
            s, e = int(f[3]), int(f[4])
            for p in a.get("Parent", "").split(","):
                if p:
                    subfeat[p][kind].append((s, e))

for f, a in pending_tx:
    for p in a["Parent"].split(","):
        if p in genes:
            t = dict(id=a["ID"], type=f[2], start=int(f[3]), end=int(f[4]),
                     gene=p)
            tx[t["id"]] = t
            genes[p]["tx"].append(t["id"])

# ------------------------------------------- representative transcript/gene
for g in genes.values():
    if not g["tx"]:
        g["rep"] = None
        continue
    def key(tid):
        t = tx[tid]
        ex = subfeat[tid]["exon"]
        exlen = sum(e - s + 1 for s, e in ex)
        return (-(t["end"] - t["start"] + 1), 0 if t["type"] == "mRNA" else 1,
                -exlen, -len(ex), tid)
    g["rep"] = min(g["tx"], key=key)
    types = {tx[t]["type"] for t in g["tx"]}
    if types == {"pseudogene"}:
        g["class"] = "pseudogene"
    elif tx[g["rep"]]["type"] == "mRNA":
        g["class"] = "coding"
    else:
        g["class"] = "noncoding"
    for k in ("exon", "cds", "utr5", "utr3"):
        subfeat[g["rep"]][k].sort()

usable = [g for g in genes.values() if g["rep"]]

# ------------------------------------------------------------------ indexes
by_cs = defaultdict(list)        # (chr,strand) -> genes sorted by start
for g in usable:
    by_cs[(g["chr"], g["strand"])].append(g)
idx = {}
for k, lst in by_cs.items():
    lst.sort(key=lambda g: g["start"])
    starts = [g["start"] for g in lst]
    maxlen = max(g["end"] - g["start"] + 1 for g in lst)
    ends_sorted = sorted(lst, key=lambda g: g["end"])
    idx[k] = (lst, starts, maxlen, ends_sorted, [g["end"] for g in ends_sorted])


def overlapping(c, strand, p):
    if (c, strand) not in idx:
        return []
    lst, starts, maxlen, _, _ = idx[(c, strand)]
    lo = bisect.bisect_left(starts, p - maxlen)
    hi = bisect.bisect_right(starts, p)
    return [g for g in lst[lo:hi] if g["start"] <= p <= g["end"]]


def nearest_upstream(c, strand, p):
    if (c, strand) not in idx:
        return None
    lst, starts, _, ends_sorted, ends = idx[(c, strand)]
    if strand == "+":            # gene end < p, closest
        i = bisect.bisect_left(ends, p) - 1
        if i >= 0 and p - ends[i] <= INTERGENIC_WINDOW:
            return ends_sorted[i]
    else:                        # gene start > p, closest
        i = bisect.bisect_right(starts, p)
        if i < len(lst) and starts[i] - p <= INTERGENIC_WINDOW:
            return lst[i]
    return None


def inside(p, ivs):
    return any(s <= p <= e for s, e in ivs)


def exon_label(p, exons, strand):
    """Exon-rank label for non-coding transcripts; Intron if between exons."""
    n = len(exons)
    for i, (s, e) in enumerate(exons):
        if s <= p <= e:
            if n == 1:
                return "Single exon"
            rank = i if strand == "+" else n - 1 - i   # 0 = 5'-most
            if rank == 0:
                return "5'-most exon"
            if rank == n - 1:
                return "3'-most exon"
            return "Internal exon"
    return "Intron"


def pas_type(g, p):
    if g["class"] == "pseudogene":
        return "Pseudogene"
    t = tx[g["rep"]]
    if p < t["start"]:
        return "Upstream" if g["strand"] == "+" else "Downstream"
    if p > t["end"]:
        return "Downstream" if g["strand"] == "+" else "Upstream"
    sf = subfeat[g["rep"]]
    exons = sf["exon"] or [(t["start"], t["end"])]
    if g["class"] == "coding":
        if inside(p, sf["utr3"]):
            return "3'UTR"
        if inside(p, sf["cds"]):
            return "CDS"
        if inside(p, sf["utr5"]):
            return "5'UTR"
    return exon_label(p, exons, g["strand"])


# ----------------------------------------------------------------- annotate
rows = []
n_pas = 0
with open(PAS_FILE) as fh:
    for line in fh:
        f = line.rstrip("\n").split("\t")
        if len(f) < 4 or not f[2].isdigit():
            continue
        n_pas += 1
        c, p, strand = f[1], int(f[2]), f[3]
        pid = f"{c}:{strand}:{p}"
        hits = overlapping(c, strand, p)
        if hits:
            for g in hits:
                rows.append((c, p, strand, pid, g["name"], g["id"], pas_type(g, p)))
        else:
            g = nearest_upstream(c, strand, p)
            rows.append((c, p, strand, pid, g["name"] if g else "NA",
                         g["id"] if g else "NA", "Intergenic"))

rows = sorted(set(rows), key=lambda r: (r[0], r[1], r[2], r[5]))  # input has a few duplicate positions
with open(OUT_FILE, "w") as out:
    out.write("PAS_ID\tGeneSymbol\tGeneID\tPAS_type\n")
    for r in rows:
        out.write("\t".join(map(str, r[3:])) + "\n")

print(f"genes parsed: {len(genes)}  with transcripts: {len(usable)}", file=sys.stderr)
print(f"PAS in: {n_pas}  rows out: {len(rows)}", file=sys.stderr)
