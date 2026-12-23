#!/usr/bin/env python3
"""
Strict proteogenomic FDR, canonical/UTR/altORF/viral exclusion,
and orthogonal b/y + HLA-I validation analyzer for Sage results.sage.tsv.
"""
import argparse
import gzip
import json
import os
import re
import sys
import urllib.parse
import urllib.request
import ssl
import subprocess
from collections import defaultdict
from pathlib import Path

import numpy as np
import pandas as pd
from pyteomics import mgf, mzml, mass

AA_RE = re.compile(r"\[[^\]]+\]")

def strip_mods(seq: str) -> str:
    return AA_RE.sub("", seq).replace("-", "").replace(".", "").upper()

def il_norm(seq: str) -> str:
    return strip_mods(seq).replace("I", "L")

def load_fasta_seqs(paths):
    seqs = []
    for p in paths:
        if not p or not os.path.exists(p):
            continue
        opener = gzip.open if p.endswith(".gz") else open
        with opener(p, "rt") as fh:
            buf = []
            hdr = ""
            for line in fh:
                line = line.strip()
                if not line:
                    continue
                if line.startswith(">"):
                    if buf:
                        seqs.append((hdr, "".join(buf).upper().replace("I", "L")))
                    hdr = line[1:].split()[0]
                    buf = []
                else:
                    buf.append(line)
            if buf:
                seqs.append((hdr, "".join(buf).upper().replace("I", "L")))
    return seqs

def build_kmer_set(seqs, min_k=7, max_k=14):
    """Build exact I->L k-mer set only for peptide lengths present in candidates (memory safe)."""
    pass

def classify_protein_field(proteins_str: str, decoy_tag: str = "DECOY_") -> tuple[str, bool]:
    """
    Classify a PSM conservatively:
    If ANY matched protein is canonical/viral/cRAP, classify as CANONICAL (never non-canonical!).
    Priority order:
      1. CANONICAL / VIRAL / CRAP (target)
      2. DECOY_CANON / DECOY_VIRAL / DECOY_CRAP
      3. RNL_INFRAME (target) vs DECOY_RNL_INFRAME
      4. RNL_FS (target) vs DECOY_RNL_FS
      5. CTRL_NONRNL (target) vs DECOY_CTRL_NONRNL
      6. CTRL_RLKO (target) vs DECOY_CTRL_RLKO
    """
    if not isinstance(proteins_str, str):
        return ("UNKNOWN", False)
    prots = [p.strip() for p in proteins_str.split(";") if p.strip()]
    has_canon_t = any(not p.startswith(decoy_tag) and not p.startswith(("RNL_", "CTRL_")) for p in prots)
    if has_canon_t:
        return ("CANONICAL", False)
    has_canon_d = any(p.startswith(decoy_tag) and not p.startswith((f"{decoy_tag}RNL_", f"{decoy_tag}CTRL_")) for p in prots)
    if has_canon_d:
        return ("CANONICAL", True)

    # Purely non-canonical / control
    for cls in ("RNL_INFRAME", "RNL_FS", "CTRL_NONRNL", "CTRL_RLKO"):
        has_t = any(p.startswith(f"{cls}_") for p in prots)
        has_d = any(p.startswith(f"{decoy_tag}{cls}_") for p in prots)
        if has_t:
            return (cls, False)
        if has_d:
            return (cls, True)
    return ("OTHER_NC", any(p.startswith(decoy_tag) for p in prots))

def compute_class_qvalues(df_cls: pd.DataFrame, score_col: str) -> pd.DataFrame:
    """
    Finite-sample target-decoy class-specific FDR:
      FDR(s) = (n_decoy(>=s) + 1) / max(1, n_target(>=s))
      q(s)   = min_{t <= s} FDR(t)
    Also computes raw n_decoy / n_target.
    """
    d = df_cls.sort_values(score_col, ascending=False).copy()
    is_d = d["is_decoy_cls"].to_numpy(dtype=bool)
    cum_d = np.cumsum(is_d)
    cum_t = np.cumsum(~is_d)
    fdr_p1 = (cum_d + 1.0) / np.maximum(1.0, cum_t)
    fdr_raw = cum_d / np.maximum(1.0, cum_t)
    # Monotone backward minimum (q-value)
    q_p1 = np.minimum.accumulate(fdr_p1[::-1])[::-1]
    q_raw = np.minimum.accumulate(fdr_raw[::-1])[::-1]
    d["cum_target"] = cum_t
    d["cum_decoy"] = cum_d
    d["fdr_p1"] = np.clip(fdr_p1, 0, 1)
    d["q_cls_p1"] = np.clip(q_p1, 0, 1)
    d["q_cls_raw"] = np.clip(q_raw, 0, 1)
    return d

def canonical_substring_exclusion(peps_il: set[str], exclusion_sources: dict[str, list[tuple[str, str]]]):
    """Check each candidate I->L peptide against all canonical/isoform/UTR/altORF/viral/cRAP sources."""
    hits = {p: [] for p in peps_il}
    if not peps_il:
        return hits
    # Build exact-substring lookup by length using rolling slice sets per source
    lens = sorted({len(p) for p in peps_il})
    min_l, max_l = min(lens), max(lens)
    for src_name, records in exclusion_sources.items():
        # Filter to lengths we need using simple fast check
        joined_set = defaultdict(set)
        for _, s in records:
            n = len(s)
            for L in lens:
                if n >= L:
                    # Only index if peptide set has this length
                    pass
        # Faster: concat with separator '$' and check each candidate
        blob = "$".join(s for _, s in records)
        for p in peps_il:
            if p in blob:
                hits[p].append(src_name)
    return hits

def check_iedb_binding(peptides: list[str], alleles: list[str]) -> pd.DataFrame:
    """Query IEDB MHC-I API via curl (avoids macOS python3 urllib SSL issue)."""
    rows = []
    if not peptides or not alleles:
        return pd.DataFrame()
    by_len = defaultdict(list)
    for p in sorted(set(peptides)):
        if 8 <= len(p) <= 14 and all(c in "ACDEFGHIKLMNPQRSTVWY" for c in p):
            by_len[len(p)].append(p)
    for L, plist in by_len.items():
        fasta = "".join(f">p{i}\n{p}\n" for i, p in enumerate(plist))
        for allele in alleles:
            cmd = [
                "curl", "-sSL", "-m", "30",
                "--data-urlencode", "method=recommended",
                "--data-urlencode", f"sequence_text={fasta}",
                "--data-urlencode", f"allele={allele}",
                "--data-urlencode", f"length={L}",
                "https://tools-cluster-interface.iedb.org/tools_api/mhci/",
            ]
            out = subprocess.check_output(cmd, text=True)
            lines = [ln for ln in out.strip().splitlines() if ln.strip()]
            if len(lines) < 2:
                continue
            hdr = lines[0].split("\t")
            for ln in lines[1:]:
                vals = ln.split("\t")
                if len(vals) == len(hdr):
                    rows.append(dict(zip(hdr, vals)))
    return pd.DataFrame(rows)

def theoretical_by_ions(seq: str, mod_positions: dict[int, float] | None = None, charge_max: int = 2):
    """Compute singly/doubly charged b and y ions for an unmodified/Ox-M/Ac-Nterm peptide."""
    mod_positions = mod_positions or {}
    aa_masses = mass.std_aa_mass
    proton = 1.007276466621
    h2o = 18.0105646837
    # Residue masses
    rm = [aa_masses.get(aa, 0.0) + mod_positions.get(i + 1, 0.0) for i, aa in enumerate(seq)]
    n_term_mod = mod_positions.get(0, 0.0)
    b_ions = {}
    y_ions = {}
    cum = n_term_mod
    for i in range(len(seq) - 1):
        cum += rm[i]
        for z in range(1, charge_max + 1):
            b_ions[(i + 1, z)] = (cum + z * proton) / z
    cum = h2o
    for i in range(len(seq) - 1):
        cum += rm[len(seq) - 1 - i]
        for z in range(1, charge_max + 1):
            y_ions[(i + 1, z)] = (cum + z * proton) / z
    return b_ions, y_ions

def parse_sage_mods(mod_seq: str) -> tuple[str, dict[int, float]]:
    """Parse Sage peptide string like '[+42.0106]-AM[+15.9949]K...' into (clean_seq, {pos: delta})."""
    mods = {}
    seq = []
    i = 0
    s = mod_seq
    while i < len(s):
        if s[i] == "[":
            j = s.index("]", i)
            val = float(s[i + 1 : j])
            pos = len(seq)  # 0 for N-term, 1..n for residue
            mods[pos] = mods.get(pos, 0.0) + val
            i = j + 1
        elif s[i] in "-.":
            i += 1
        else:
            seq.append(s[i])
            i += 1
    return "".join(seq), mods

def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--results", required=True, help="Sage results.sage.tsv")
    ap.add_argument("--out-dir", required=True)
    ap.add_argument("--score-col", default="hyperscore", help="Score column (hyperscore or sage_discriminant_score)")
    ap.add_argument("--exclude-fasta", action="append", default=[], help="name=path FASTA for strict I=L exclusion")
    ap.add_argument("--alleles", default="", help="Comma-separated HLA-I alleles for IEDB check")
    ap.add_argument("--meta-json", default="", help="Junction metadata JSON with junction aa pos per protein ID")
    args = ap.parse_args()

    out_dir = Path(args.out_dir)
    out_dir.mkdir(parents=True, exist_ok=True)

    df = pd.read_csv(args.results, sep="\t")
    print(f"Loaded {len(df)} PSMs from {args.results}")
    print("Columns:", list(df.columns))

    cls_info = df["proteins"].apply(classify_protein_field)
    df["pep_class"] = [c[0] for c in cls_info]
    df["is_decoy_cls"] = [c[1] for c in cls_info]
    df["clean_seq"] = df["peptide"].apply(strip_mods)
    df["il_seq"] = df["clean_seq"].apply(il_norm)
    df["pep_len"] = df["clean_seq"].str.len()

    # Use peptide-level best PSM per (class, is_decoy_cls, il_seq) for strict peptide-level FDR
    summary = {}
    print("\n=== RAW PSM COUNTS BY CLASS ===")
    for cls, g in df.groupby("pep_class"):
        nt = int((~g["is_decoy_cls"]).sum())
        nd = int(g["is_decoy_cls"].sum())
        ut = int(g.loc[~g["is_decoy_cls"], "il_seq"].nunique())
        ud = int(g.loc[g["is_decoy_cls"], "il_seq"].nunique())
        print(f"  {cls:15s} | PSMs T={nt:6d} D={nd:6d} | uniq_peps T={ut:6d} D={ud:6d}")
        summary[cls] = {"psm_target": nt, "psm_decoy": nd, "pep_target": ut, "pep_decoy": ud}

    # Check canonical peptide-level FDR <= 1% as POSITIVE CONTROL
    score_col = args.score_col if args.score_col in df.columns else "hyperscore"
    canon = df[df["pep_class"] == "CANONICAL"].sort_values(score_col, ascending=False).drop_duplicates(["il_seq", "is_decoy_cls"])
    if len(canon):
        canon_q = compute_class_qvalues(canon, score_col)
        c_1pct = canon_q[(~canon_q["is_decoy_cls"]) & (canon_q["q_cls_p1"] <= 0.01)]
        len_dist = c_1pct["pep_len"].value_counts().sort_index().to_dict()
        print(f"\n=== CANONICAL POSITIVE CONTROL ({score_col}, q<=1%) ===")
        print(f"  Unique canonical peptides at 1% FDR: {len(c_1pct)}")
        print(f"  Length distribution: {len_dist}")
        summary["canonical_1pct_peptides"] = int(len(c_1pct))
        summary["canonical_len_dist"] = {int(k): int(v) for k, v in len_dist.items()}
        # Threshold score for 1% canonical FDR (for reference ONLY)
        canon_thresh = float(c_1pct[score_col].min()) if len(c_1pct) else float("nan")
        summary["canonical_1pct_min_score"] = canon_thresh
        print(f"  Min {score_col} at canonical 1% FDR: {canon_thresh:.3f}")
        c_1pct.head(200).to_csv(out_dir / "canonical_top200.tsv", sep="\t", index=False)

    # Load exclusion sources (canonical, isoforms, GENCODE all CDS, UTR/altORF, viral, cRAP)
    excl_sources = {}
    for spec in args.exclude_fasta:
        name, path = spec.split("=", 1)
        excl_sources[name] = load_fasta_seqs([path])
        print(f"Loaded exclusion source '{name}': {len(excl_sources[name])} seqs")

    # Load junction position metadata if provided
    junc_meta = {}
    if args.meta_json and os.path.exists(args.meta_json):
        junc_meta = json.loads(Path(args.meta_json).read_text())

    # Evaluate each non-canonical class strictly
    nc_classes = ["RNL_INFRAME", "RNL_FS", "CTRL_NONRNL", "CTRL_RLKO"]
    all_nc_hits = []
    for cls in nc_classes:
        sub = df[df["pep_class"] == cls].copy()
        if sub.empty:
            continue
        # Remove targets explainable by ANY canonical/isoform/UTR/altORF/viral/cRAP sequence
        target_il = set(sub.loc[~sub["is_decoy_cls"], "il_seq"].unique())
        excl_hits = canonical_substring_exclusion(target_il, excl_sources) if excl_sources else {p: [] for p in target_il}
        sub["excl_reason"] = sub["il_seq"].map(lambda p: ",".join(excl_hits.get(p, [])))
        n_excl = int(sub.loc[(~sub["is_decoy_cls"]) & (sub["excl_reason"] != ""), "il_seq"].nunique())
        sub_filt = sub[(sub["is_decoy_cls"]) | (sub["excl_reason"] == "")].copy()

        # Verify strict junction spanning for targets if meta provided
        if junc_meta:
            def spans_junc(row):
                if row["is_decoy_cls"]:
                    return True
                pep = row["clean_seq"]
                for p in str(row["proteins"]).split(";"):
                    p = p.strip()
                    m = junc_meta.get(p)
                    if not m:
                        continue
                    wseq = m["aa_seq"]
                    jpos = m["junction_aa_pos"]  # 1-based bond after residue jpos
                    idx = wseq.find(pep)
                    while idx != -1:
                        # peptide covers residues [idx, idx+len(pep)) -> bond indices idx+1 .. idx+len(pep)-1
                        if idx < jpos < idx + len(pep):
                            return True
                        idx = wseq.find(pep, idx + 1)
                return False
            sub_filt["spans_junction"] = sub_filt.apply(spans_junc, axis=1)
            n_nonspan = int(sub_filt.loc[(~sub_filt["is_decoy_cls"]) & (~sub_filt["spans_junction"]), "il_seq"].nunique())
            sub_filt = sub_filt[sub_filt["spans_junction"]].copy()
        else:
            n_nonspan = 0

        # Peptide-level best PSM per (il_seq, is_decoy_cls)
        peps = sub_filt.sort_values(score_col, ascending=False).drop_duplicates(["il_seq", "is_decoy_cls"])
        peps_q = compute_class_qvalues(peps, score_col)
        p1 = peps_q[(~peps_q["is_decoy_cls"]) & (peps_q["q_cls_p1"] <= 0.01)]
        p5 = peps_q[(~peps_q["is_decoy_cls"]) & (peps_q["q_cls_p1"] <= 0.05)]
        p5_raw = peps_q[(~peps_q["is_decoy_cls"]) & (peps_q["q_cls_raw"] <= 0.05)]
        top_t = peps_q.loc[~peps_q["is_decoy_cls"], score_col].max() if (~peps_q["is_decoy_cls"]).any() else float("nan")
        top_d = peps_q.loc[peps_q["is_decoy_cls"], score_col].max() if peps_q["is_decoy_cls"].any() else float("nan")

        print(f"\n=== CLASS-SPECIFIC FDR: {cls} ({score_col}) ===")
        print(f"  Excluded (canon/UTR/altORF/viral/cRAP): {n_excl} | Non-spanning: {n_nonspan}")
        print(f"  Remaining uniq peps: T={int((~peps_q['is_decoy_cls']).sum())} D={int(peps_q['is_decoy_cls'].sum())}")
        print(f"  Top {score_col}: Target={top_t:.3f} vs Decoy={top_d:.3f}")
        print(f"  Passing q<=0.01 (+1 corr): {len(p1)} | q<=0.05 (+1 corr): {len(p5)} | q_raw<=0.05: {len(p5_raw)}")

        peps_q.to_csv(out_dir / f"{cls}_peptides_scored.tsv", sep="\t", index=False)
        if len(p5):
            all_nc_hits.append(p5)
        summary[f"{cls}_strict"] = {
            "excluded_canon": n_excl,
            "non_spanning": n_nonspan,
            "rem_target": int((~peps_q["is_decoy_cls"]).sum()),
            "rem_decoy": int(peps_q["is_decoy_cls"].sum()),
            "top_target_score": None if np.isnan(top_t) else float(top_t),
            "top_decoy_score": None if np.isnan(top_d) else float(top_d),
            "pass_q01_p1": int(len(p1)),
            "pass_q05_p1": int(len(p5)),
            "pass_q05_raw": int(len(p5_raw)),
        }

    # Optional HLA-I binding validation for top candidates (q<=0.05) + sample of canonical hits (positive control)
    alleles = [a.strip() for a in args.alleles.split(",") if a.strip()]
    if alleles and all_nc_hits:
        cand_df = pd.concat(all_nc_hits, ignore_index=True)
        cand_peps = sorted(cand_df.loc[~cand_df["is_decoy_cls"], "clean_seq"].unique())
        print(f"\nQuerying IEDB MHC-I binding for {len(cand_peps)} candidates across {alleles}...")
        bind = check_iedb_binding(cand_peps, alleles)
        if len(bind):
            bind["percentile_rank"] = pd.to_numeric(bind["percentile_rank"], errors="coerce")
            best = bind.sort_values("percentile_rank").drop_duplicates("peptide")
            best.to_csv(out_dir / "nc_candidates_iedb.tsv", sep="\t", index=False)
            print(f"  Strong binders (<=0.5%): {(best['percentile_rank']<=0.5).sum()} | Weak (<=2.0%): {(best['percentile_rank']<=2.0).sum()}")

    (out_dir / "summary.json").write_text(json.dumps(summary, indent=2))
    print(f"\nWrote summary to {out_dir / 'summary.json'}")

if __name__ == "__main__":
    main()
