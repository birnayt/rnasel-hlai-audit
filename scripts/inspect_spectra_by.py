#!/usr/bin/env python3
"""
Inspect and plot annotated MS2 b/y fragment spectra for any candidate non-canonical PSM,
specifically verifying ions flanking/crossing the exact junction bond!
"""
import argparse
import json
import re
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from pyteomics import mgf, mzml, mass

def parse_sage_mods(mod_seq: str):
    mods = {}
    seq = []
    i = 0
    while i < len(mod_seq):
        if mod_seq[i] == "[":
            j = mod_seq.index("]", i)
            val = float(mod_seq[i + 1 : j])
            pos = len(seq)
            mods[pos] = mods.get(pos, 0.0) + val
            i = j + 1
        elif mod_seq[i] in "-.":
            i += 1
        else:
            seq.append(mod_seq[i])
            i += 1
    return "".join(seq), mods

def calc_by(seq: str, mods: dict, max_z: int = 2):
    proton = 1.007276466621
    h2o = 18.0105646837
    rm = [mass.std_aa_mass.get(aa, 0.0) + mods.get(i + 1, 0.0) for i, aa in enumerate(seq)]
    b, y = {}, {}
    cum = mods.get(0, 0.0)
    for i in range(len(seq) - 1):
        cum += rm[i]
        for z in range(1, max_z + 1):
            b[(i + 1, z)] = (cum + z * proton) / z
    cum = h2o
    for i in range(len(seq) - 1):
        cum += rm[len(seq) - 1 - i]
        for z in range(1, max_z + 1):
            y[(i + 1, z)] = (cum + z * proton) / z
    return b, y

def fetch_spectrum(ms_path: str, scannr: str):
    if ms_path.lower().endswith(".mgf"):
        with mgf.read(ms_path) as reader:
            for sp in reader:
                params = sp.get("params", {})
                s = str(params.get("scans", ""))
                t = str(params.get("title", ""))
                if scannr in (s, t) or f"scan={scannr}" in t or f"index={scannr}" in t:
                    return sp["m/z array"], sp["intensity array"]
    else:
        with mzml.read(ms_path) as reader:
            for sp in reader:
                sid = str(sp.get("id", ""))
                if f"scan={scannr}" in sid or sid == scannr:
                    return sp["m/z array"], sp["intensity array"]
    return None, None

def annotate_and_plot(mzs, ints, mod_seq, jpos_in_pep, out_png, ppm_tol=20.0, title_extra=""):
    seq, mods = parse_sage_mods(mod_seq)
    b, y = calc_by(seq, mods, max_z=2)
    rel = ints / max(1e-9, ints.max()) * 100.0

    matched = []
    b_hits = set()
    y_hits = set()
    for (idx, z), theo in b.items():
        tol = theo * ppm_tol * 1e-6
        d = np.abs(mzs - theo)
        k = int(np.argmin(d))
        if d[k] <= tol and rel[k] >= 1.0:
            matched.append(("b", idx, z, mzs[k], rel[k], (mzs[k] - theo) / theo * 1e6))
            b_hits.add(idx)
    for (idx, z), theo in y.items():
        tol = theo * ppm_tol * 1e-6
        d = np.abs(mzs - theo)
        k = int(np.argmin(d))
        if d[k] <= tol and rel[k] >= 1.0:
            matched.append(("y", idx, z, mzs[k], rel[k], (mzs[k] - theo) / theo * 1e6))
            y_hits.add(idx)

    # Junction bond sits between residue jpos_in_pep and jpos_in_pep+1 (1-based)
    n = len(seq)
    y_j = n - jpos_in_pep
    j_left_ok = (jpos_in_pep in b_hits) or ((y_j + 1) in y_hits)
    j_right_ok = ((jpos_in_pep + 1) in b_hits) or (y_j in y_hits)

    if out_png:
        fig, ax = plt.subplots(figsize=(11, 4.2), dpi=150)
        ax.vlines(mzs, 0, rel, color="#cbd5e1", linewidth=0.7)
        for kind, idx, z, mz, ri, ppm in matched:
            col = "#2563eb" if kind == "b" else "#dc2626"
            ax.vlines([mz], 0, [ri], color=col, linewidth=1.3)
            if ri >= 8.0 or idx in (jpos_in_pep, jpos_in_pep + 1) or (kind == "y" and idx in (y_j, y_j + 1)):
                lbl = f"{kind}{idx}{'+'*z}"
                ax.text(mz, ri + 1.8, lbl, color=col, fontsize=7, ha="center", rotation=90)
        seq_disp = seq[:jpos_in_pep] + "|" + seq[jpos_in_pep:] if 0 < jpos_in_pep < n else seq
        ax.set_title(f"{seq_disp} ({mod_seq})  |  b={len(b_hits)}/{n-1} y={len(y_hits)}/{n-1}  {title_extra}", fontsize=10)
        ax.set_xlabel("m/z")
        ax.set_ylabel("Relative Intensity (%)")
        ax.set_ylim(0, 118)
        ax.spines["top"].set_visible(False)
        ax.spines["right"].set_visible(False)
        fig.tight_layout()
        fig.savefig(out_png)
        plt.close(fig)

    return {
        "seq": seq,
        "b_matched": sorted(b_hits),
        "y_matched": sorted(y_hits),
        "n_bonds": n - 1,
        "jpos_in_pep": jpos_in_pep,
        "junc_left_covered": bool(j_left_ok),
        "junc_right_covered": bool(j_right_ok),
        "n_matched_peaks": len(matched),
        "median_frag_ppm": float(np.median([abs(x[5]) for x in matched])) if matched else None,
        "tic_explained_pct": float(sum(x[4] for x in matched) / max(1e-9, rel.sum()) * 100.0),
    }

def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--psms-tsv", required=True)
    ap.add_argument("--meta-json", required=True)
    ap.add_argument("--ms-dir", required=True)
    ap.add_argument("--out-dir", required=True)
    ap.add_argument("--top-n", type=int, default=10)
    args = ap.parse_args()

    out_dir = Path(args.out_dir)
    out_dir.mkdir(parents=True, exist_ok=True)
    meta = json.loads(Path(args.meta_json).read_text())
    df = pd.read_csv(args.psms_tsv, sep="\t")
    df = df[~df["is_decoy_cls"]].head(args.top_n)

    reports = []
    for i, row in df.iterrows():
        fn = Path(str(row["filename"])).name
        ms_path = str(Path(args.ms_dir) / fn)
        sc = str(row["scannr"])
        m_sc = re.search(r"scan=(\d+)", sc)
        if m_sc:
            sc = m_sc.group(1)
        mzs, ints = fetch_spectrum(ms_path, sc)
        if mzs is None:
            print(f"[MISS] spectrum {sc} in {ms_path}")
            continue
        clean, _ = parse_sage_mods(str(row["peptide"]))
        jpos_pep = -1
        for p in str(row["proteins"]).split(";"):
            p = p.strip()
            if p in meta:
                w = meta[p]["aa_seq"]
                idx = w.find(clean)
                if idx != -1:
                    jpos_pep = meta[p]["junction_aa_pos"] - idx
                    break
        out_png = out_dir / f"cand_{i}_{clean}.png"
        rep = annotate_and_plot(
            mzs, ints, str(row["peptide"]), jpos_pep, out_png,
            title_extra=f"scan={sc} {fn} q={row.get('q_cls_p1', float('nan')):.3g}"
        )
        rep["filename"] = fn
        rep["scan"] = sc
        rep["proteins"] = str(row["proteins"])
        reports.append(rep)
        print(f"  {clean:14s} b={len(rep['b_matched'])}/{rep['n_bonds']} y={len(rep['y_matched'])}/{rep['n_bonds']} juncL={rep['junc_left_covered']} juncR={rep['junc_right_covered']} ppm={rep['median_frag_ppm']} TIC={rep['tic_explained_pct']:.1f}%")
    (out_dir / "spectral_audit.json").write_text(json.dumps(reports, indent=2))

if __name__ == "__main__":
    main()
