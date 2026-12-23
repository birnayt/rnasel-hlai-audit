#!/usr/bin/env python3
"""
Extract internal mRNA deletions (15..400 nt) from minimap2 SAM/PAF alignments
of Nanopore direct RNA-seq reads (PRJNA1269731: SRR33793356 WT+2-5A vs SRR33793357 WT mock)
against mane_v44_cds.tsv.
Checks full microhomology interval [mh_min, mh_max] for UU/UA (TT/TA in DNA) at both cuts,
filters exon boundaries (+/- 5 nt), and writes the exact same TSV schema as split_junction_finder!
"""
import argparse
import re
import sys
from collections import defaultdict
from pathlib import Path

CIGAR_RE = re.compile(r"(\d+)([MIDNSHP=X])")

def load_mane(mane_tsv: Path):
    txs = {}
    with open(mane_tsv) as fh:
        for line in fh:
            tx_id, gene, s0, e0, seq = line.rstrip("\n").split("\t")
            txs[tx_id] = (gene, int(s0), int(e0), seq)
    return txs

def load_exon_bounds(path: Path):
    bnds = {}
    with open(path) as fh:
        fh.readline()
        for line in fh:
            tx_id, gene, mane_s, gene_s = line.rstrip("\n").split("\t")
            bnds[tx_id] = sorted({int(x) for x in gene_s.split(",") if x})
    return bnds

def near_bnd(c1, c2, blist, win=5):
    for b in blist:
        if abs(c1 - b) <= win or abs(c2 - b) <= win:
            return True
    return False

def is_uu_ua(a, b): return a == "T" and b in ("T", "A")
def is_ug(a, b):    return a == "T" and b == "G"

def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--mane", required=True)
    ap.add_argument("--exon-bounds", required=True)
    ap.add_argument("--out", required=True)
    ap.add_argument("--out-tx", required=True)
    ap.add_argument("--min-del", type=int, default=15)
    ap.add_argument("--max-del", type=int, default=400)
    ap.add_argument("--min-flank", type=int, default=20)
    ap.add_argument("--min-mapq", type=int, default=20)
    args = ap.parse_args()

    mane = load_mane(Path(args.mane))
    bnds = load_exon_bounds(Path(args.exon_bounds))

    counts = defaultdict(lambda: [0, 0, 0])  # (tx, l1, l2) -> [n_fwd, n_rev, mh] + meta
    tx_colin = defaultdict(int)
    n_aln = 0

    for line in sys.stdin:
        if line.startswith("@"):
            continue
        cols = line.rstrip("\n").split("\t")
        if len(cols) < 11:
            continue
        flag = int(cols[1])
        if flag & 0x904:  # unmapped, secondary, supplementary
            continue
        mapq = int(cols[4])
        if mapq < args.min_mapq:
            continue
        tx_id = cols[2]
        if tx_id not in mane:
            continue
        is_rev = bool(flag & 0x10)
        pos0 = int(cols[3]) - 1
        cigar = cols[5]
        if cigar == "*":
            continue
        n_aln += 1
        tx_colin[tx_id] += 1

        # Parse CIGAR; look for D or N operations of length [min_del, max_del] flanked by >= min_flank aligned bases
        ops = [(int(n), op) for n, op in CIGAR_RE.findall(cigar)]
        ref_pos = pos0
        gene, s0, e0, seq = mane[tx_id]
        seq_len = len(seq)
        # Precompute total reference aligned bases before & after each op
        aligned_before = 0
        total_aligned = sum(n for n, op in ops if op in ("M", "=", "X"))
        for n, op in ops:
            if op in ("D", "N") and args.min_del <= n <= args.max_del:
                if aligned_before >= args.min_flank and (total_aligned - aligned_before) >= args.min_flank:
                    c1 = ref_pos
                    c2 = ref_pos + n
                    if 2 <= c1 and c2 < seq_len - 1:
                        # Left-shift across microhomology
                        l1, l2 = c1, c2
                        while l1 > 2 and l2 > 2 and seq[l1 - 1] == seq[l2 - 1]:
                            l1 -= 1; l2 -= 1
                        r1, r2 = c1, c2
                        while r1 < seq_len - 1 and r2 < seq_len - 1 and seq[r1] == seq[r2]:
                            r1 += 1; r2 += 1
                        mh = r1 - l1
                        key = (tx_id, l1, l2)
                        rec = counts[key]
                        if is_rev: rec[1] += 1
                        else: rec[0] += 1
                        rec[2] = mh
            if op in ("M", "=", "X"):
                aligned_before += n
                ref_pos += n
            elif op in ("D", "N"):
                ref_pos += n

    print(f"Parsed {n_aln:,} primary alignments (MAPQ>={args.min_mapq}), {len(counts):,} raw candidate deletions", file=sys.stderr)

    with open(args.out, "w") as fo:
        fo.write("tx_id\tgene\tcut1\tcut2\tdel_len\tmh_len\tmotif_cls\td1\td2\tin_cds\tn_reads\tn_fwd\tn_rev\ttx_colinear\tnear_exon\n")
        for (tx_id, l1, l2), (nf, nr, mh) in counts.items():
            gene, s0, e0, seq = mane[tx_id]
            found_both = found_ug = any_rnl = False
            best_h = 0
            for h in range(mh + 1):
                c1, c2 = l1 + h, l2 + h
                if c1 < 2 or c2 < 2: continue
                u1 = is_uu_ua(seq[c1-2], seq[c1-1])
                u2 = is_uu_ua(seq[c2-2], seq[c2-1])
                g1 = is_ug(seq[c1-2], seq[c1-1])
                g2 = is_ug(seq[c2-2], seq[c2-1])
                if u1 and u2:
                    found_both = True; best_h = h; break
                if (u1 and g2) or (g1 and u2):
                    found_ug = True; best_h = h
                if u1 or u2 or g1 or g2:
                    any_rnl = True
            if found_both: mcls = "BOTH_UU_UA"
            elif found_ug: mcls = "ONE_UG"
            elif not any_rnl: mcls = "CONTROL_NONRNL"
            else: mcls = "OTHER"
            bc1, bc2 = l1 + best_h, l2 + best_h
            in_cds = 1 if (bc1 >= s0 and bc2 <= e0) else 0
            ne = 1 if near_bnd(l1, l2, bnds.get(tx_id, []), 5) else 0
            d1 = seq[bc1-2:bc1]
            d2 = seq[bc2-2:bc2]
            fo.write(f"{tx_id}\t{gene}\t{l1}\t{l2}\t{l2-l1}\t{mh}\t{mcls}\t{d1}\t{d2}\t{in_cds}\t{nf+nr}\t{nf}\t{nr}\t{tx_colin[tx_id]}\t{ne}\n")

    with open(args.out_tx, "w") as ft:
        ft.write("tx_id\tgene\tlen\tcolinear_reads\n")
        for tx_id, (gene, s0, e0, seq) in sorted(mane.items()):
            ft.write(f"{tx_id}\t{gene}\t{len(seq)}\t{tx_colin.get(tx_id, 0)}\n")

if __name__ == "__main__":
    main()
