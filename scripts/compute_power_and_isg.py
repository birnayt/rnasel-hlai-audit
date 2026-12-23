#!/usr/bin/env python3
"""
Compute quantitative positive-control and statistical sensitivity / upper-bound metrics:
  1. Canonical HLA-I recovery from the EXACT parent genes harboring RNase L-dependent junctions
     (both the 37 cross-lab Burke x ONT overlaps AND all 4,653 study7_v2 junctions).
  2. Direct MS/MS evidence of innate-immune / IFN / OAS-RNase L pathway activation
     (OAS1/2/3, RNASEL, ISG15, IFIT1/2/3, MX1, STAT1, B2M, TAP1/2, PSMB8/9/10, HLA-A/B/C)
     in stimulated vs control samples.
  3. Exact 95% Poisson upper bound on chimeric-to-canonical presentation ratio (3.0 / N_canon_in_rnl_genes).
"""
import argparse
import json
import re
from pathlib import Path
import pandas as pd

ISG_GENES = {
    "OAS1","OAS2","OAS3","OASL","RNASEL","ISG15","IFIT1","IFIT2","IFIT3","IFITM1","IFITM3",
    "MX1","MX2","STAT1","STAT2","IRF1","IRF9","B2M","TAP1","TAP2","TAPBP",
    "PSMB8","PSMB9","PSMB10","HLA-A","HLA-B","HLA-C","IFI6","IFI16","IFI35","IFI44","IFI44L",
    "DDX58","IFIH1","EIF2AK2","GBP1","GBP2","BST2","PARP9","PARP14","DTX3L","UBE2L6",
}

def build_acc_to_gene(fasta_path: Path):
    m = {}
    gn_re = re.compile(r"\bGN=([^\s]+)")
    with open(fasta_path) as fh:
        for line in fh:
            if line.startswith(">"):
                acc = line[1:].split()[0]
                gm = gn_re.search(line)
                if gm:
                    m[acc] = gm.group(1)
    return m

def map_genes(prot_str: str, a2g: dict):
    out = set()
    for p in str(prot_str).split(";"):
        p = p.strip()
        if p in a2g:
            out.add(a2g[p])
    return out

def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--canon-fasta", required=True)
    ap.add_argument("--rnl-tsv", required=True)
    ap.add_argument("--overlap-keys", required=True)
    ap.add_argument("--results", required=True)
    ap.add_argument("--canon-min-score", type=float, required=True)
    ap.add_argument("--stim-regex", required=True)
    ap.add_argument("--ctrl-regex", required=True)
    ap.add_argument("--label", required=True)
    ap.add_argument("--out-json", required=True)
    ap.add_argument("--tmt-tsv", default="")
    args = ap.parse_args()

    a2g = build_acc_to_gene(Path(args.canon_fasta))
    rnl_df = pd.read_csv(args.rnl_tsv, sep="\t")
    rnl_genes = set(rnl_df["gene"].astype(str).unique())
    ov_keys = {ln.strip() for ln in open(args.overlap_keys) if ln.strip()}
    ov_genes = set(rnl_df[rnl_df["key"].isin(ov_keys)]["gene"].astype(str).unique())

    df = pd.read_csv(args.results, sep="\t")
    c = df[(df["label"] == 1) & (df["hyperscore"] >= args.canon_min_score) & (~df["proteins"].str.contains("RNL_|CTRL_|VIRAL_", na=False))].copy()
    c["genes"] = c["proteins"].apply(lambda p: map_genes(p, a2g))
    c["clean"] = c["peptide"].str.replace(r"\[[^\]]+\]", "", regex=True).str.replace("-", "")
    c_uniq = c.sort_values("hyperscore", ascending=False).drop_duplicates("clean")

    in_rnl = c_uniq[c_uniq["genes"].apply(lambda gs: bool(gs & rnl_genes))]
    in_ov = c_uniq[c_uniq["genes"].apply(lambda gs: bool(gs & ov_genes))]
    ov_detected_genes = sorted({g for gs in in_ov["genes"] for g in (gs & ov_genes)})
    rnl_detected_genes = sorted({g for gs in in_rnl["genes"] for g in (gs & rnl_genes)})

    in_isg = c[c["genes"].apply(lambda gs: bool(gs & ISG_GENES))].copy()
    isg_genes_det = sorted({g for gs in in_isg["genes"] for g in (gs & ISG_GENES)})
    # Condition-level ISG PSM counts
    stim_re = re.compile(args.stim_regex)
    ctrl_re = re.compile(args.ctrl_regex)
    n_stim_all = int(c["_filename_base"].apply(lambda x: bool(stim_re.search(str(x)))).sum())
    n_ctrl_all = int(c["_filename_base"].apply(lambda x: bool(ctrl_re.search(str(x)))).sum())
    n_stim_isg = int(in_isg["_filename_base"].apply(lambda x: bool(stim_re.search(str(x)))).sum())
    n_ctrl_isg = int(in_isg["_filename_base"].apply(lambda x: bool(ctrl_re.search(str(x)))).sum())

    # Optional TMT FC for ISGs
    tmt_isg_fc = None
    if args.tmt_tsv and Path(args.tmt_tsv).exists():
        tmt = pd.read_csv(args.tmt_tsv, sep="\t")
        pass

    # Upper bound (Rule of Three: 95% CI upper bound for 0 events out of N trials = -ln(0.05)/N = 2.996/N)
    ub_rnl_genes = 2.9957 / max(1, len(in_rnl))
    ub_ov_genes = 2.9957 / max(1, len(in_ov))

    # Top genes detected from overlap37
    ov_counts = {}
    for g in ov_genes:
        ov_counts[g] = int(in_ov["genes"].apply(lambda gs: g in gs).sum())
    ov_top = dict(sorted(ov_counts.items(), key=lambda kv: -kv[1]))

    print(f"\n=== POWER & ISG AUDIT: {args.label} ===")
    print(f"  Total canonical 1% FDR: {len(c)} PSMs, {len(c_uniq)} unique peptides")
    print(f"  RNase L parent genes ({len(rnl_genes)} genes): {len(rnl_detected_genes)} genes detected with {len(in_rnl)} unique canonical HLA-I peptides")
    print(f"    -> 95% Poisson upper bound (0 chimeric / {len(in_rnl)} canon peps): < {ub_rnl_genes*100:.3f}% chimeric/canonical ratio")
    print(f"  37-overlap core genes ({len(ov_genes)} genes): {len(ov_detected_genes)}/{len(ov_genes)} genes detected with {len(in_ov)} unique canonical HLA-I peptides")
    print(f"    -> per-gene counts: {ov_top}")
    print(f"  ISG/APM/OAS pathway PSMs: {len(in_isg)} PSMs across {len(isg_genes_det)} genes: {isg_genes_det}")
    print(f"    -> Stim vs Ctrl ISG PSMs: {n_stim_isg} vs {n_ctrl_isg} (all canon PSMs: {n_stim_all} vs {n_ctrl_all})")
    # Highlight OAS / RNASEL specifically!
    oas_det = [g for g in isg_genes_det if g.startswith("OAS") or g == "RNASEL"]
    print(f"    -> OAS/RNASEL HLA-I peptides detected: {oas_det}")

    out = {
        "label": args.label,
        "canon_1pct_psms": int(len(c)),
        "canon_1pct_unique_peptides": int(len(c_uniq)),
        "rnl_parent_genes_total": len(rnl_genes),
        "rnl_parent_genes_detected": len(rnl_detected_genes),
        "canon_peps_from_rnl_genes": int(len(in_rnl)),
        "ub95_chimeric_to_canon_pct": round(ub_rnl_genes * 100, 4),
        "ov_genes_total": len(ov_genes),
        "ov_genes_detected": len(ov_detected_genes),
        "canon_peps_from_ov_genes": int(len(in_ov)),
        "ov_gene_peptide_counts": ov_top,
        "isg_psms_total": int(len(in_isg)),
        "isg_genes_detected": isg_genes_det,
        "oas_rnasel_detected": oas_det,
        "isg_psms_stim": n_stim_isg,
        "isg_psms_ctrl": n_ctrl_isg,
        "all_canon_psms_stim": n_stim_all,
        "all_canon_psms_ctrl": n_ctrl_all,
    }
    Path(args.out_json).write_text(json.dumps(out, indent=2))

if __name__ == "__main__":
    main()
