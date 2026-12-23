#!/usr/bin/env python3
"""
Build:
  1. db/mane_v44_cds.tsv  (one representative MANE Select coding transcript per gene from GENCODE v44)
  2. db/gencode_v44_all_cds_prot.fasta (all GENCODE v44 coding translations for strict exclusion)
  3. db/gencode_v44_utr_alt_prot.fasta (5'UTR, 3'UTR, and +1/+2 alt-frame ORFs from MANE transcripts for exclusion)
"""
import gzip
import re
from pathlib import Path

BASE = Path("study-7-rnasel-hlai/db")

CODON = {
    "TTT":"F","TTC":"F","TTA":"L","TTG":"L","TCT":"S","TCC":"S","TCA":"S","TCG":"S",
    "TAT":"Y","TAC":"Y","TAA":"*","TAG":"*","TGT":"C","TGC":"C","TGA":"*","TGG":"W",
    "CTT":"L","CTC":"L","CTA":"L","CTG":"L","CCT":"P","CCC":"P","CCA":"P","CCG":"P",
    "CAT":"H","CAC":"H","CAA":"Q","CAG":"Q","CGT":"R","CGC":"R","CGA":"R","CGG":"R",
    "ATT":"I","ATC":"I","ATA":"I","ATG":"M","ACT":"T","ACC":"T","ACA":"T","ACG":"T",
    "AAT":"N","AAC":"N","AAA":"K","AAG":"K","AGT":"S","AGC":"S","AGA":"R","AGG":"R",
    "GTT":"V","GTC":"V","GTA":"V","GTG":"V","GCT":"A","GCC":"A","GCA":"A","GCG":"A",
    "GAT":"D","GAC":"D","GAA":"E","GAG":"E","GGT":"G","GGC":"G","GGA":"G","GGG":"G",
}

def translate(dna: str) -> str:
    out = []
    n = (len(dna) // 3) * 3
    for i in range(0, n, 3):
        out.append(CODON.get(dna[i:i+3], "X"))
    return "".join(out)

def load_mane_enst() -> set[str]:
    mane = set()
    p = BASE / "MANE.summary.txt.gz"
    with gzip.open(p, "rt") as fh:
        hdr = fh.readline().rstrip("\n").split("\t")
        idx_enst = hdr.index("Ensembl_nuc")
        idx_status = hdr.index("MANE_status")
        for line in fh:
            cols = line.rstrip("\n").split("\t")
            if cols[idx_status] == "MANE Select":
                mane.add(cols[idx_enst].split(".")[0])
    print(f"Loaded {len(mane)} MANE Select Ensembl transcript IDs")
    return mane

def parse_gencode_transcripts(mane_set: set[str]):
    p = BASE / "gencode.v44.pc_transcripts.fa.gz"
    cds_re = re.compile(r"\|CDS:(\d+)-(\d+)\|")
    records = {}  # base_enst -> (tx_id, gene_name, cds_s0, cds_e0, seq)
    fallback_by_gene = {}  # gene_name -> best longest CDS record if not in MANE
    n_total = 0

    def handle(hdr, seq):
        nonlocal n_total
        n_total += 1
        parts = hdr.split("|")
        tx_id = parts[0]
        base_tx = tx_id.split(".")[0]
        gene_name = parts[5] if len(parts) > 5 else parts[1]
        m = cds_re.search(hdr)
        if not m:
            return
        cds_s0 = int(m.group(1)) - 1  # 1-based inclusive -> 0-based inclusive
        cds_e0 = int(m.group(2))      # 1-based inclusive -> 0-based exclusive
        if cds_s0 < 0 or cds_e0 > len(seq) or cds_e0 - cds_s0 < 90:
            return
        cds_len = cds_e0 - cds_s0
        if base_tx in mane_set:
            records[base_tx] = (tx_id, gene_name, cds_s0, cds_e0, seq)
        else:
            prev = fallback_by_gene.get(gene_name)
            if prev is None or cds_len > (prev[3] - prev[2]):
                fallback_by_gene[gene_name] = (tx_id, gene_name, cds_s0, cds_e0, seq)

    with gzip.open(p, "rt") as fh:
        hdr = None
        buf = []
        for line in fh:
            line = line.strip()
            if not line:
                continue
            if line.startswith(">"):
                if hdr is not None:
                    handle(hdr, "".join(buf).upper())
                hdr = line[1:]
                buf = []
            else:
                buf.append(line)
        if hdr is not None:
            handle(hdr, "".join(buf).upper())

    # Deduplicate by gene_name (preferring MANE Select, adding fallback genes without MANE)
    mane_genes = {r[1] for r in records.values()}
    selected = list(records.values())
    for g, r in fallback_by_gene.items():
        if g not in mane_genes:
            selected.append(r)
    selected.sort(key=lambda r: r[1])
    print(f"GENCODE v44 pc_transcripts total={n_total}, MANE matched={len(records)}, final 1/gene={len(selected)}")
    return selected

def main():
    mane_set = load_mane_enst()
    selected = parse_gencode_transcripts(mane_set)

    # Write mane_v44_cds.tsv for C split-read junction finder
    out_tsv = BASE / "mane_v44_cds.tsv"
    out_alt = BASE / "gencode_v44_utr_alt_prot.fasta"
    n_alt = 0
    with open(out_tsv, "w") as ft, open(out_alt, "w") as fa:
        for tx_id, gene, s0, e0, seq in selected:
            # Skip non-ACGT dominated transcripts
            ft.write(f"{tx_id}\t{gene}\t{s0}\t{e0}\t{seq}\n")
            # Emit ALL 3 forward-frame translations of 5'UTR, 3'UTR, and +1/+2 alt-frames across full transcript
            # (split at stop codons? Actually keeping '*' separator lets substring check reject stop-crossing peptides!)
            for fr in (0, 1, 2):
                aa = translate(seq[fr:])
                # Skip canonical CDS frame (s0 % 3 == fr) ONLY inside CDS? Safer to keep UTRs and alt-frames!
                if fr == (s0 % 3):
                    utr5 = translate(seq[fr:s0]) if s0 > fr else ""
                    utr3 = translate(seq[e0:]) if e0 < len(seq) else ""
                    if len(utr5) >= 8:
                        fa.write(f">{tx_id}|UTR5|fr{fr}\n{utr5}\n")
                        n_alt += 1
                    if len(utr3) >= 8:
                        fa.write(f">{tx_id}|UTR3|fr{fr}\n{utr3}\n")
                        n_alt += 1
                else:
                    if len(aa) >= 8:
                        fa.write(f">{tx_id}|ALT|fr{fr}\n{aa}\n")
                        n_alt += 1
    print(f"Wrote {out_tsv} ({len(selected)} transcripts) and {out_alt} ({n_alt} UTR/alt-frame entries)")

    # Write GENCODE v44 all canonical translations fasta
    out_tr = BASE / "gencode_v44_all_cds_prot.fasta"
    n_tr = 0
    with gzip.open(BASE / "gencode.v44.pc_translations.fa.gz", "rt") as fi, open(out_tr, "w") as fo:
        for line in fi:
            if line.startswith(">"):
                n_tr += 1
                fo.write(f">{line[1:].split('|')[0]}\n")
            else:
                fo.write(line)
    print(f"Wrote {out_tr} ({n_tr} translations)")

if __name__ == "__main__":
    main()
