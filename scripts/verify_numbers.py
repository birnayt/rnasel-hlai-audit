"""Verify numerical consistency and typography across rnasel-hlai-audit public files."""

from __future__ import annotations

import json
import re
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
DATA = ROOT / "results" / "summary_data"


def main() -> int:
    errors: list[str] = []
    cohorts = json.loads((DATA / "all_cohorts_summary.json").read_text(encoding="utf-8"))
    burke = json.loads((DATA / "burke_rna_summary.json").read_text(encoding="utf-8"))
    ont = json.loads((DATA / "ont_rna_summary.json").read_text(encoding="utf-8"))

    total_canon = sum(c["canon_1pct_unique_peptides"] for c in cohorts)
    total_rnl_peps = sum(c["canon_peps_from_rnl_genes"] for c in cohorts)
    pooled_ub = 2.9957 / total_rnl_peps * 100.0
    total_hits = sum(c["rnl_hits_q01"] + c["rnl_hits_q05_p1"] for c in cohorts)

    if total_canon != 16036:
        errors.append(f"Expected 16036 canonical peptides, got {total_canon}")
    if total_rnl_peps != 6880:
        errors.append(f"Expected 6880 RNL parent-gene peptides, got {total_rnl_peps}")
    if total_hits != 0:
        errors.append(f"Expected 0 validated RNL hits, got {total_hits}")
    if abs(pooled_ub - 0.04354) > 0.001:
        errors.append(f"Unexpected pooled UB: {pooled_ub:.4f}%")
    if burke["wt_only_both_uu_ua_distinct"] != 1827:
        errors.append(f"Unexpected Burke WT-only count: {burke['wt_only_both_uu_ua_distinct']}")
    if ont["burke_overlap_25a_excl"] != 37:
        errors.append(f"Unexpected ONT 2-5A overlap count: {ont['burke_overlap_25a_excl']}")

    for fn in ["README.md", "MANUSCRIPT.md", "SUBMISSION_GUIDE.md", "CITATION.cff"]:
        txt = (ROOT / fn).read_text(encoding="utf-8")
        if "gmail.com" in txt.lower():
            errors.append(f"Personal Gmail found in {fn}")
        if "/Volumes/" in txt or "/Users/" in txt:
            errors.append(f"Local machine path found in {fn}")
        for bad in ("\u2014", "\u2013"):
            if bad in txt:
                errors.append(f"Forbidden dash {repr(bad)} in {fn}")
        in_code = False
        for i, ln in enumerate(txt.splitlines(), 1):
            if ln.strip().startswith("```"):
                in_code = not in_code
                continue
            if in_code:
                continue
            stripped = re.sub(r"`[^`]*`", "", ln)
            if "--" in stripped:
                errors.append(f"Forbidden '--' in {fn}:{i}: {ln[:80]}")

    for fig in [
        "figures/fig1_rna_replication.png",
        "figures/fig2_hlai_results.png",
        "figures/fig3_forensic_traps.png",
        "figures/fig4_kihvlklkk_ms2.png",
    ]:
        if not (ROOT / fig).exists():
            errors.append(f"Missing figure: {fig}")

    if errors:
        for e in errors:
            print("ERROR:", e)
        return 1

    print(
        f"ALL CHECKS PASSED: 4 cohorts, {total_canon:,} canonical peptides, "
        f"{total_rnl_peps:,} RNL parent-gene peptides, UB < {pooled_ub:.3f}%, "
        f"0 validated hits, 0 forbidden dashes."
    )
    return 0


if __name__ == "__main__":
    sys.exit(main())
