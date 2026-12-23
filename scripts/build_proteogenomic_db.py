#!/usr/bin/env python3
"""
Build a strict proteogenomic FASTA + junction metadata JSON combining:
  - Canonical human Swiss-Prot + isoforms (UniProt UP000005640)
  - Universal protein contaminants (cRAP/HaoGroup)
  - Viral proteome(s) (H3N2, Reovirus T3D, etc.)
  - Track A: RNase L-dependent UU/UA junction peptides (in-frame PRIMARY, +1/+2 frameshift SECONDARY)
  - Track B: Matched negative-control junction peptides (CONTROL_NONRNL and CTRL_RLKO)
  - Explicit class-tagged reversed decoys (DECOY_*) so Sage runs with generate_decoys=false
    and we compute exact class-specific FDR <= 1%!
"""
import argparse
import gzip
import json
from pathlib import Path
import pandas as pd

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
    return "".join(CODON.get(dna[i:i+3], "X") for i in range(0, (len(dna) // 3) * 3, 3))

def load_mane(mane_tsv: Path):
    mane = {}
    with open(mane_tsv) as fh:
        for line in fh:
            tx_id, gene, s0, e0, seq = line.rstrip("\n").split("\t")
            mane[tx_id] = (gene, int(s0), int(e0), seq)
    return mane

def load_fasta(path: Path, prefix: str = ""):
    recs = []
    opener = gzip.open if str(path).endswith(".gz") else open
    with opener(path, "rt") as fh:
        hdr = None
        buf = []
        for line in fh:
            line = line.strip()
            if not line:
                continue
            if line.startswith(">"):
                if hdr is not None:
                    recs.append((prefix + hdr, "".join(buf).upper().replace("*", "")))
                hdr = line[1:].split()[0].replace(";", "_")
                buf = []
            else:
                buf.append(line)
        if hdr is not None:
            recs.append((prefix + hdr, "".join(buf).upper().replace("*", "")))
    return recs

def extract_junction_peptides(row, mane, flank_aa=14):
    """
    Given a transcript deletion (cut1, cut2) inside CDS, stitch:
      fused = seq[:cut1] + seq[cut2:]
    In-frame translation follows canonical start codon cds_s0.
    Returns list of (sub_tag, aa_window, junction_aa_pos).
      - 'INFRAME': upstream codon frame continued across junction up to first stop codon (len >= 8)
      - 'FS': only emitted if deletion length % 3 != 0 (novel out-of-frame tail >= 2 aa before stop)
    """
    tx = row["tx_id"]
    if tx not in mane:
        return []
    gene, s0, e0, seq = mane[tx]
    cut1 = int(row["cut1"])
    cut2 = int(row["cut2"])
    if cut1 < s0 or cut2 > e0 or cut1 <= s0 + 9 or cut2 >= e0 - 9:
        return []
    fused = seq[:cut1] + seq[cut2:]
    # Codon index in fused containing cut1
    j_nt_rel = cut1 - s0  # 0-based nt offset inside CDS where 3' fragment starts
    aa_start_idx = max(0, (j_nt_rel // 3) - flank_aa)
    nt_win_start = s0 + aa_start_idx * 3
    j_aa_pos = (j_nt_rel // 3) - aa_start_idx  # bond after residue j_aa_pos (or inside codon j_aa_pos)
    if (j_nt_rel % 3) != 0:
        j_aa_pos += 1  # codon containing junction is at index j_nt_rel//3 -> 1-based residue index +1
    # Translate forward from nt_win_start up to first stop codon or flank_aa past junction
    max_aa = j_aa_pos + flank_aa + 2
    sub_dna = fused[nt_win_start : nt_win_start + max_aa * 3]
    aa_full = translate(sub_dna)
    # Trim at first stop codon
    stop_idx = aa_full.find("*")
    if stop_idx != -1:
        aa_full = aa_full[:stop_idx]
    if "X" in aa_full or len(aa_full) < 8:
        return []
    # Keep only if at least 1 aa remains strictly after the junction bond (i.e. len(aa_full) > j_aa_pos)
    if len(aa_full) <= j_aa_pos or j_aa_pos < 1:
        return []
    if (cut2 - cut1) % 3 == 0:
        return [("INFRAME", aa_full, j_aa_pos)]
    else:
        return [("FS", aa_full, j_aa_pos)]

def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--mane", required=True)
    ap.add_argument("--canonical", required=True)
    ap.add_argument("--crap", default="")
    ap.add_argument("--viral", action="append", default=[])
    ap.add_argument("--rnl-tsv", required=True, help="RNase L-dependent UU/UA junctions TSV")
    ap.add_argument("--ctrl-nonrnl-tsv", required=True, help="Matched non-RNase L motif control junctions TSV")
    ap.add_argument("--ctrl-rlko-tsv", default="", help="Optional RLKO-present UU/UA control junctions TSV")
    ap.add_argument("--out-fasta", required=True)
    ap.add_argument("--out-meta", required=True)
    ap.add_argument("--sage-decoys", action="store_true", help="Write targets only; let Sage generate pseudo-reversed decoys preserving P1/Pomega")
    args = ap.parse_args()

    mane = load_mane(Path(args.mane))
    entries = []
    meta = {}

    # 1. Canonical + cRAP + viral
    canon = load_fasta(Path(args.canonical))
    entries.extend(canon)
    print(f"Canonical human: {len(canon)}")
    if args.crap and Path(args.crap).exists():
        crap = load_fasta(Path(args.crap), prefix="CONTAM_")
        entries.extend(crap)
        print(f"Contaminants: {len(crap)}")
    for vp in args.viral:
        if Path(vp).exists():
            vf = load_fasta(Path(vp), prefix="VIRAL_")
            entries.extend(vf)
            print(f"Viral ({vp}): {len(vf)}")

    # 2. Junction windows helper
    def add_junc_table(tsv_path: str, class_prefix: str, separate_fs: bool = False):
        if not tsv_path or not Path(tsv_path).exists():
            return 0
        df = pd.read_csv(tsv_path, sep="\t")
        seen_aa = set()
        added = 0
        for _, row in df.iterrows():
            res = extract_junction_peptides(row, mane, flank_aa=14)
            for tag, aa, jpos in res:
                if aa in seen_aa:
                    continue
                seen_aa.add(aa)
                cls = f"RNL_{tag}" if separate_fs else class_prefix
                pid = f"{cls}_{row['gene']}_{row['cut1']}_{row['cut2']}_r{row['n_reads']}"
                entries.append((pid, aa))
                meta[pid] = {
                    "aa_seq": aa,
                    "junction_aa_pos": int(jpos),
                    "tx_id": str(row["tx_id"]),
                    "gene": str(row["gene"]),
                    "cut1": int(row["cut1"]),
                    "cut2": int(row["cut2"]),
                    "del_len": int(row["del_len"]),
                    "mh_len": int(row["mh_len"]),
                    "d1": str(row["d1"]),
                    "d2": str(row["d2"]),
                    "n_reads": int(row["n_reads"]),
                    "class": cls,
                }
                added += 1
        print(f"Added {added} unique junction windows from {tsv_path} (separate_fs={separate_fs}, prefix={class_prefix})")
        return added

    add_junc_table(args.rnl_tsv, "RNL", separate_fs=True)
    add_junc_table(args.ctrl_nonrnl_tsv, "CTRL_NONRNL", separate_fs=False)
    if args.ctrl_rlko_tsv:
        add_junc_table(args.ctrl_rlko_tsv, "CTRL_RLKO", separate_fs=False)

    # Write targets + explicit reversed decoys (preserving exact class prefix after DECOY_!)
    out_fa = Path(args.out_fasta)
    with open(out_fa, "w") as fo:
        for pid, seq in entries:
            if not seq or len(seq) < 8:
                continue
            fo.write(f">{pid}\n{seq}\n")
        if not args.sage_decoys:
            for pid, seq in entries:
                if not seq or len(seq) < 8:
                    continue
                fo.write(f">DECOY_{pid}\n{seq[::-1]}\n")

    Path(args.out_meta).write_text(json.dumps(meta, indent=2))
    print(f"Wrote {out_fa} ({len(entries)} targets, sage_decoys={args.sage_decoys}) and {args.out_meta}")

if __name__ == "__main__":
    main()
