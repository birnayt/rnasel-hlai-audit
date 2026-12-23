#!/usr/bin/env python3
"""
Compare WT poly(I:C) vs RNASEL KO poly(I:C) deletion junctions from split_junction_finder.
Applies strict exon-boundary filtering (+/- 5 nt of ANY MANE or gene-level isoform exon boundary)
and microhomology stratification (mh_len <= 1 vs all).
Outputs:
  - rnl_wt_only_both_uu_ua.tsv        (PRIMARY Track A: WT-only, BOTH_UU_UA, CDS, exon-filtered)
  - rnl_wt_only_one_ug.tsv            (SECONDARY Track A2: WT-only, ONE_UG, CDS, exon-filtered)
  - ctrl_nonrnl_matched.tsv           (Track B1: CONTROL_NONRNL, CDS, exon-filtered, WT/KO pooled)
  - ctrl_rlko_uu_ua.tsv               (Track B2: RLKO-present BOTH_UU_UA, CDS, exon-filtered)
  - rna_validation_summary.json       (Exact WT vs RLKO junction rates per 100M colinear reads!)
"""
import argparse
import json
from pathlib import Path
import numpy as np
import pandas as pd

def load_exon_bounds(path: Path, use_all_gene: bool = True):
    bnds = {}
    with open(path) as fh:
        fh.readline()
        for line in fh:
            tx_id, gene, mane_s, gene_s = line.rstrip("\n").split("\t")
            src = gene_s if use_all_gene else mane_s
            bnds[tx_id] = sorted({int(x) for x in src.split(",") if x})
    return bnds

def near_boundary(cut1: int, cut2: int, blist: list[int], win: int = 5) -> bool:
    for b in blist:
        if abs(cut1 - b) <= win or abs(cut2 - b) <= win:
            return True
    return False

def load_and_filter(jpath: Path, txpath: Path, bnds: dict, win: int = 5):
    df = pd.read_csv(jpath, sep="\t")
    tx = pd.read_csv(txpath, sep="\t")
    tot_colin = int(tx["colinear_reads"].sum())
    df["near_exon"] = [near_boundary(int(c1), int(c2), bnds.get(t, []), win)
                       for t, c1, c2 in zip(df["tx_id"], df["cut1"], df["cut2"])]
    df["key"] = df["tx_id"].astype(str) + ":" + df["cut1"].astype(str) + ":" + df["cut2"].astype(str)
    return df, tot_colin

def summarize(name: str, df: pd.DataFrame, tot_colin: int):
    clean = df[(~df["near_exon"]) & (df["in_cds"] == 1)]
    out = {"total_colinear_reads": tot_colin, "near_exon_excluded": int(df["near_exon"].sum())}
    print(f"\n=== {name} (colinear={tot_colin:,}, near_exon_excl={out['near_exon_excluded']:,}) ===")
    for mcls in ("BOTH_UU_UA", "ONE_UG", "CONTROL_NONRNL", "OTHER"):
        sub = clean[clean["motif_cls"] == mcls]
        sub_lm = sub[sub["mh_len"] <= 1]
        n_dist = len(sub)
        n_reads = int(sub["n_reads"].sum())
        n_lm = len(sub_lm)
        rate_dist = 1e6 * n_dist / max(1, tot_colin)
        rate_reads = 1e6 * n_reads / max(1, tot_colin)
        rate_lm = 1e6 * n_lm / max(1, tot_colin)
        print(f"  {mcls:15s} | distinct={n_dist:6d} ({rate_dist:7.2f}/M colin) | reads={n_reads:6d} ({rate_reads:7.2f}/M) | mh<=1: {n_lm:6d} ({rate_lm:7.2f}/M)")
        out[mcls] = {
            "distinct": n_dist, "reads": n_reads, "distinct_mh_le1": n_lm,
            "distinct_per_M_colin": round(rate_dist, 3),
            "reads_per_M_colin": round(rate_reads, 3),
            "mh_le1_per_M_colin": round(rate_lm, 3),
        }
    return clean, out

def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--wt-junc", nargs="+", required=True)
    ap.add_argument("--wt-tx", nargs="+", required=True)
    ap.add_argument("--ko-junc", nargs="+", required=True)
    ap.add_argument("--ko-tx", nargs="+", required=True)
    ap.add_argument("--exon-bounds", required=True)
    ap.add_argument("--out-dir", required=True)
    args = ap.parse_args()

    out_dir = Path(args.out_dir)
    out_dir.mkdir(parents=True, exist_ok=True)
    bnds = load_exon_bounds(Path(args.exon_bounds), use_all_gene=True)

    # Pool WT and KO replicates cleanly
    def pool_runs(jpaths, tpaths):
        dfs = []
        tot_colin = 0
        for jp, tp in zip(jpaths, tpaths):
            d, c = load_and_filter(Path(jp), Path(tp), bnds, win=5)
            d["run"] = Path(jp).stem
            dfs.append(d)
            tot_colin += c
        full = pd.concat(dfs, ignore_index=True)
        agg = full.groupby(
            ["key", "tx_id", "gene", "cut1", "cut2", "del_len", "mh_len", "motif_cls", "d1", "d2", "in_cds", "near_exon"],
            as_index=False,
        ).agg(
            n_reads=("n_reads", "sum"),
            n_fwd=("n_fwd", "sum"),
            n_rev=("n_rev", "sum"),
            n_runs=("run", "nunique"),
            tx_colinear=("tx_colinear", "sum"),
        )
        return agg, tot_colin

    wt_all, wt_col = pool_runs(args.wt_junc, args.wt_tx)
    ko_all, ko_col = pool_runs(args.ko_junc, args.ko_tx)

    wt_clean, wt_sum = summarize("WT poly(I:C) [CDS, exon-filtered]", wt_all, wt_col)
    ko_clean, ko_sum = summarize("RLKO poly(I:C) [CDS, exon-filtered]", ko_all, ko_col)

    ko_keys = set(ko_clean["key"].unique())
    wt_keys = set(wt_clean["key"].unique())

    # WT-only RNase L BOTH_UU_UA junctions (and separate multi-read / multi-run stats)
    wt_only_uu = wt_clean[(wt_clean["motif_cls"] == "BOTH_UU_UA") & (~wt_clean["key"].isin(ko_keys))].sort_values(
        ["n_runs", "n_reads", "mh_len"], ascending=[False, False, True]
    )
    wt_only_ug = wt_clean[(wt_clean["motif_cls"] == "ONE_UG") & (~wt_clean["key"].isin(ko_keys))].sort_values(
        ["n_runs", "n_reads", "mh_len"], ascending=[False, False, True]
    )
    # Matched negative control 1: CONTROL_NONRNL (absent of UU/UA/UG at both cuts) in WT/KO
    ctrl_nonrnl = pd.concat([wt_clean, ko_clean], ignore_index=True)
    ctrl_nonrnl = ctrl_nonrnl[ctrl_nonrnl["motif_cls"] == "CONTROL_NONRNL"].drop_duplicates("key").sort_values("n_reads", ascending=False)
    # Matched negative control 2: RLKO-present BOTH_UU_UA (RNase L-independent artifacts / RT switches!)
    ctrl_rlko = ko_clean[ko_clean["motif_cls"] == "BOTH_UU_UA"].sort_values("n_reads", ascending=False)

    # Also print fold enrichment WT vs RLKO!
    print("\n=== WT vs RLKO ENRICHMENT (EXACT CONJECTURE #26 REPLICATION CHECK) ===")
    enrich = {}
    for mcls in ("BOTH_UU_UA", "ONE_UG", "CONTROL_NONRNL", "OTHER"):
        wr = wt_sum[mcls]["distinct_per_M_colin"]
        kr = ko_sum[mcls]["distinct_per_M_colin"]
        fc = wr / max(0.01, kr)
        wr_lm = wt_sum[mcls]["mh_le1_per_M_colin"]
        kr_lm = ko_sum[mcls]["mh_le1_per_M_colin"]
        fc_lm = wr_lm / max(0.01, kr_lm)
        print(f"  {mcls:15s} | all FC={fc:6.2f}x ({wr:.2f} vs {kr:.2f}) | mh<=1 FC={fc_lm:6.2f}x ({wr_lm:.2f} vs {kr_lm:.2f})")
        enrich[mcls] = {"fc_all": round(fc, 3), "fc_mh_le1": round(fc_lm, 3)}

    print(f"\nWT-only BOTH_UU_UA CDS exon-filtered: {len(wt_only_uu)} distinct ({(wt_only_uu['n_reads']>=2).sum()} with >=2 reads, {(wt_only_uu['mh_len']<=1).sum()} with mh<=1)")
    print(f"WT-only ONE_UG CDS exon-filtered:     {len(wt_only_ug)} distinct")
    print(f"CTRL_NONRNL CDS exon-filtered:        {len(ctrl_nonrnl)} distinct")
    print(f"CTRL_RLKO BOTH_UU_UA CDS exon-filt:   {len(ctrl_rlko)} distinct")

    wt_only_uu.to_csv(out_dir / "rnl_wt_only_both_uu_ua.tsv", sep="\t", index=False)
    wt_only_ug.to_csv(out_dir / "rnl_wt_only_one_ug.tsv", sep="\t", index=False)
    ctrl_nonrnl.to_csv(out_dir / "ctrl_nonrnl_matched.tsv", sep="\t", index=False)
    ctrl_rlko.to_csv(out_dir / "ctrl_rlko_uu_ua.tsv", sep="\t", index=False)

    # Also print top 15 genes by WT-only BOTH_UU_UA junctions
    top_genes = wt_only_uu["gene"].value_counts().head(15).to_dict()
    print(f"Top 15 genes (WT-only BOTH_UU_UA): {top_genes}")
    summary = {
        "wt": wt_sum, "rlko": ko_sum, "enrichment_wt_vs_rlko": enrich,
        "wt_only_both_uu_ua_distinct": int(len(wt_only_uu)),
        "wt_only_both_uu_ua_ge2reads": int((wt_only_uu["n_reads"] >= 2).sum()),
        "wt_only_both_uu_ua_mh_le1": int((wt_only_uu["mh_len"] <= 1).sum()),
        "wt_only_one_ug_distinct": int(len(wt_only_ug)),
        "ctrl_nonrnl_distinct": int(len(ctrl_nonrnl)),
        "ctrl_rlko_distinct": int(len(ctrl_rlko)),
        "top_genes": top_genes,
    }
    (out_dir / "rna_validation_summary.json").write_text(json.dumps(summary, indent=2))

if __name__ == "__main__":
    main()
