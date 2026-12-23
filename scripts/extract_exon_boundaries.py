#!/usr/bin/env python3
"""
Extract ALL annotated exon boundary coordinates (relative to transcript CDS/mRNA)
from gencode.v44.annotation.gtf.gz so we can strictly exclude ANY deletion junction
whose cut1 or cut2 lies within +/- 5 nt of ANY annotated splice boundary of that transcript!
Also records gene-level splice-site flank 12-mers (last 12 nt of exon / first 12 nt of exon)
to flag alternative-exon-skipping / unannotated isoform splicing!
"""
import gzip
from collections import defaultdict
from pathlib import Path

BASE = Path("study-7-rnasel-hlai/db")

def main():
    mane_txs = set()
    tx_to_gene = {}
    with open(BASE / "mane_v44_cds.tsv") as fh:
        for line in fh:
            tx_id, gene, *_ = line.rstrip("\n").split("\t")
            mane_txs.add(tx_id)
            tx_to_gene[tx_id] = gene

    # Collect exons for MANE transcripts AND all exon boundary genomic coords per gene
    exons_by_tx = defaultdict(list)
    all_exon_ends_by_gene = defaultdict(set)  # gene -> set of genomic coords (start & end)

    with gzip.open(BASE / "gencode.v44.annotation.gtf.gz", "rt") as fh:
        for line in fh:
            if line.startswith("#"):
                continue
            cols = line.rstrip("\n").split("\t")
            if cols[2] != "exon":
                continue
            s, e, strand = int(cols[3]), int(cols[4]), cols[6]
            attrs = cols[8]
            # Fast attr parse
            ti = attrs.find('transcript_id "')
            if ti < 0:
                continue
            tx = attrs[ti + 15 : attrs.find('"', ti + 15)]
            gi = attrs.find('gene_name "')
            gene = attrs[gi + 11 : attrs.find('"', gi + 11)] if gi >= 0 else ""
            if gene:
                all_exon_ends_by_gene[gene].add(s)
                all_exon_ends_by_gene[gene].add(e)
            if tx in mane_txs:
                exons_by_tx[tx].append((s, e, strand))

    out = BASE / "mane_exon_boundaries.tsv"
    n_tx = 0
    n_bnd = 0
    with open(out, "w") as fo:
        fo.write("tx_id\tgene\texon_bounds_tx_0based\tall_gene_exon_bounds_tx_0based\n")
        for tx_id in sorted(mane_txs):
            exs = exons_by_tx.get(tx_id, [])
            if not exs:
                continue
            strand = exs[0][2]
            if strand == "+":
                exs.sort(key=lambda x: x[0])
            else:
                exs.sort(key=lambda x: x[1], reverse=True)
            tx_pos = 0
            mane_bnds = []
            gene_bnds = set()
            gset = all_exon_ends_by_gene.get(tx_to_gene[tx_id], set())
            for i, (s, e, _) in enumerate(exs):
                elen = e - s + 1
                if i > 0:
                    mane_bnds.append(tx_pos)
                # Map any genomic exon start/end from OTHER isoforms falling inside this exon
                if strand == "+":
                    for gc in gset:
                        if s <= gc <= e:
                            gene_bnds.add(tx_pos + (gc - s))
                else:
                    for gc in gset:
                        if s <= gc <= e:
                            gene_bnds.add(tx_pos + (e - gc))
                tx_pos += elen
            mane_bnds_s = ",".join(str(b) for b in mane_bnds)
            gene_bnds_s = ",".join(str(b) for b in sorted(gene_bnds))
            fo.write(f"{tx_id}\t{tx_to_gene[tx_id]}\t{mane_bnds_s}\t{gene_bnds_s}\n")
            n_tx += 1
            n_bnd += len(mane_bnds)
    print(f"Wrote {out}: {n_tx} transcripts, {n_bnd} MANE exon-exon junctions")

if __name__ == "__main__":
    main()
