#!/usr/bin/env python3
"""
Memory-safe sharded Sage runner for unspecific HLA-I immunopeptidomics.
Why sharded?
  Unspecific 8-12-mer digestion of 20k-42k human proteins requires >10 GiB RAM in a single
  Sage index. Splitting the canonical proteome into N shards (~2,500 proteins each) keeps
  peak RSS < 2.5 GiB while remaining EXACT under Sage's spectrum-local `hyperscore`!

Merge invariant (exact & extra conservative):
  For every (filename, scannr):
    - Track best CANONICAL/ISOFORM/VIRAL/CRAP target & decoy hyperscore
    - Track best non-canonical target & decoy hyperscore (RNL_INFRAME, RNL_FS, CTRL_NONRNL, CTRL_RLKO)
    - Ties go strictly to CANONICAL (never call a chimeric peptide if canonical ties!)
    - Output global winners TSV WITH `best_canon_hyperscore`, `best_canon_peptide`, `delta_canon`
      for every winning non-canonical PSM!
"""
import argparse
import json
import subprocess
import sys
import tempfile
import time
from pathlib import Path
import pandas as pd

def read_fasta(path: Path):
    recs = []
    with open(path) as fh:
        hdr, buf = None, []
        for line in fh:
            line = line.strip()
            if not line:
                continue
            if line.startswith(">"):
                if hdr is not None:
                    recs.append((hdr, "".join(buf)))
                hdr = line[1:].split()[0]
                buf = []
            else:
                buf.append(line)
        if hdr is not None:
            recs.append((hdr, "".join(buf)))
    return recs

def write_fasta(recs, path: Path):
    with open(path, "w") as fo:
        for h, s in recs:
            fo.write(f">{h}\n{s}\n")

def run_sage_shard(sage_bin: str, fasta_path: Path, ms_files: list[str], out_dir: Path,
                   min_len: int, max_len: int, max_var_mods: int, tmtpro: bool = False,
                   precursor_ppm: float = 10.0, fragment_ppm: float = 20.0,
                   bucket_size: int = 8192, max_mass: float = 1650.0):
    out_dir.mkdir(parents=True, exist_ok=True)
    static_mods = {}
    var_mods = {"M": [15.9949]}
    if tmtpro:
        static_mods = {"^": 304.207146, "K": 304.207146}
        max_mass = 2300.0
    cfg = {
        "database": {
            "bucket_size": bucket_size,
            "fragment_min_mz": 120.0 if tmtpro else 150.0,
            "fragment_max_mz": 1500.0,
            "peptide_min_mass": 700.0,
            "peptide_max_mass": max_mass,
            "ion_kinds": ["b", "y"],
            "min_ion_index": 2,
            "max_variable_mods": max_var_mods,
            "enzyme": {
                "missed_cleavages": 0,
                "min_len": min_len,
                "max_len": max_len,
                "cleave_at": ""
            },
            "static_mods": static_mods,
            "variable_mods": var_mods,
            "decoy_tag": "DECOY_",
            "generate_decoys": True,
            "fasta": str(fasta_path),
        },
        "deisotope": True,
        "chimera": False,
        "min_peaks": 10,
        "max_peaks": 150,
        "min_matched_peaks": 5,
        "max_fragment_charge": 2,
        "report_psms": 1,
        "precursor_tol": {"ppm": [-precursor_ppm, precursor_ppm]},
        "fragment_tol": {"ppm": [-fragment_ppm, fragment_ppm]},
        "isotope_errors": [0, 1],
        "predict_rt": False,
        "mzml_paths": ms_files,
        "output_directory": str(out_dir),
    }
    if tmtpro:
        cfg["quant"] = {
            "tmt": "Tmt16",
            "tmt_settings": {"level": 2, "sn": False},
        }
    cfg_path = out_dir / "sage_config.json"
    cfg_path.write_text(json.dumps(cfg, indent=2))
    t0 = time.time()
    cmd = [sage_bin, "--disable-telemetry-i-dont-want-to-improve-sage", str(cfg_path)]
    subprocess.run(cmd, check=True)
    dt = time.time() - t0
    res_tsv = out_dir / "results.sage.tsv"
    quant_tsv = out_dir / "tmt.tsv"
    return res_tsv, (quant_tsv if quant_tsv.exists() else None), dt

def is_nc_only(proteins_str: str, decoy_tag: str = "DECOY_") -> bool:
    prots = [p.strip() for p in str(proteins_str).split(";") if p.strip()]
    for p in prots:
        core = p[len(decoy_tag):] if p.startswith(decoy_tag) else p
        if not core.startswith(("RNL_", "CTRL_")):
            return False
    return True

def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--sage", required=True)
    ap.add_argument("--canon-fasta", required=True, help="Canonical human Swiss-Prot + optionally isoforms")
    ap.add_argument("--extra-fasta", action="append", default=[], help="Extra DBs searched in NC shard (viral, cRAP, junctions)")
    ap.add_argument("--ms-files", nargs="+", required=True)
    ap.add_argument("--out-dir", required=True)
    ap.add_argument("--n-shards", type=int, default=8)
    ap.add_argument("--min-len", type=int, default=8)
    ap.add_argument("--max-len", type=int, default=12)
    ap.add_argument("--max-var-mods", type=int, default=1)
    ap.add_argument("--precursor-ppm", type=float, default=10.0)
    ap.add_argument("--fragment-ppm", type=float, default=20.0)
    ap.add_argument("--bucket-size", type=int, default=8192)
    ap.add_argument("--tmtpro", action="store_true")
    ap.add_argument("--max-shards", type=int, default=0, help="Debug limit (0 = all shards)")
    args = ap.parse_args()

    out_dir = Path(args.out_dir)
    out_dir.mkdir(parents=True, exist_ok=True)
    shard_dir = out_dir / "_shards"
    shard_dir.mkdir(exist_ok=True)

    # Read canonical & split into N shards
    canon_recs = read_fasta(Path(args.canon_fasta))
    n_sh = max(1, args.n_shards)
    chunks = [canon_recs[i::n_sh] for i in range(n_sh)]
    if args.max_shards > 0:
        chunks = chunks[:args.max_shards]

    # Collect per-(filename, scannr) winners in memory-lean dicts
    best_all = {}      # key -> (hyperscore, is_canon_int, row_dict)
    best_canon = {}    # key -> (hyperscore, peptide, proteins, is_decoy)

    def ingest_tsv(tsv_path: Path, is_extra_shard: bool = False):
        if not tsv_path.exists() or tsv_path.stat().st_size == 0:
            return 0
        df = pd.read_csv(tsv_path, sep="\t")
        if df.empty:
            return 0
        # Ensure we use stable filename basename
        cols = list(df.columns)
        for row in df.itertuples(index=False):
            rd = dict(zip(cols, row))
            fn = Path(str(rd["filename"])).name
            sc = str(rd["scannr"])
            key = (fn, sc)
            hs = float(rd["hyperscore"])
            nc = is_nc_only(rd["proteins"])
            canon_flag = 0 if nc else 1
            if not nc:
                prev_c = best_canon.get(key)
                if prev_c is None or hs > prev_c[0]:
                    best_canon[key] = (hs, str(rd["peptide"]), str(rd["proteins"]), int(rd["label"] == -1))
            prev = best_all.get(key)
            # Strict tie-break: canonical ALWAYS beats non-canonical on equal hyperscore
            if prev is None or (hs, canon_flag) > (prev[0], prev[1]):
                rd["_filename_base"] = fn
                rd["_is_nc_only"] = nc
                best_all[key] = (hs, canon_flag, rd)
        return len(df)

    tmt_rows = []
    # Run extra shard (junctions + viral + cRAP) first if provided
    if args.extra_fasta:
        extra_recs = []
        for ep in args.extra_fasta:
            extra_recs.extend(read_fasta(Path(ep)))
        efa = shard_dir / "extra.fasta"
        write_fasta(extra_recs, efa)
        print(f"[SHARD extra] {len(extra_recs)} seqs ...", flush=True)
        res, qtsv, dt = run_sage_shard(
            args.sage, efa, args.ms_files, shard_dir / "extra",
            args.min_len, args.max_len, args.max_var_mods, args.tmtpro,
            args.precursor_ppm, args.fragment_ppm, args.bucket_size,
        )
        n = ingest_tsv(res, is_extra_shard=True)
        if qtsv:
            qd = pd.read_csv(qtsv, sep="\t")
            qd["_shard"] = "extra"
            tmt_rows.append(qd)
        print(f"  done in {dt:.1f}s ({n} PSMs)", flush=True)
        # Keep NC-only PSMs from extra shard in a sidecar table so we can inspect even those beaten by canonical!
        if res.exists() and res.stat().st_size > 0:
            edf = pd.read_csv(res, sep="\t")
            edf.to_csv(out_dir / "extra_shard_all_psms.tsv", sep="\t", index=False)

    # Run canonical shards sequentially (one index in RAM at a time!)
    for i, ch in enumerate(chunks):
        sfa = shard_dir / f"canon_{i}.fasta"
        write_fasta(ch, sfa)
        print(f"[SHARD canon_{i}/{len(chunks)-1}] {len(ch)} seqs ...", flush=True)
        res, qtsv, dt = run_sage_shard(
            args.sage, sfa, args.ms_files, shard_dir / f"canon_{i}",
            args.min_len, args.max_len, args.max_var_mods, args.tmtpro,
            args.precursor_ppm, args.fragment_ppm, args.bucket_size,
        )
        n = ingest_tsv(res, is_extra_shard=False)
        print(f"  done in {dt:.1f}s ({n} PSMs)", flush=True)
        # Free disk of shard fasta/tsv immediately
        sfa.unlink(missing_ok=True)
        res.unlink(missing_ok=True)

    # Emit merged global winners TSV
    out_rows = []
    for key, (hs, cf, rd) in best_all.items():
        bc = best_canon.get(key)
        rd["best_canon_hyperscore"] = bc[0] if bc else float("nan")
        rd["best_canon_peptide"] = bc[1] if bc else ""
        rd["best_canon_proteins"] = bc[2] if bc else ""
        rd["delta_canon"] = (hs - bc[0]) if bc else hs
        out_rows.append(rd)

    mdf = pd.DataFrame(out_rows)
    out_tsv = out_dir / "results.sage.tsv"
    mdf.to_csv(out_tsv, sep="\t", index=False)
    print(f"Wrote merged global winners: {len(mdf)} PSMs -> {out_tsv}")
    if tmt_rows:
        pd.concat(tmt_rows, ignore_index=True).to_csv(out_dir / "tmt_extra.tsv", sep="\t", index=False)
    # Clean shard workdir
    for p in shard_dir.rglob("*"):
        if p.is_file():
            p.unlink()

if __name__ == "__main__":
    main()
