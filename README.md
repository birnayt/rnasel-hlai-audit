# rnasel-hlai-audit

[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.25582314.svg)](https://doi.org/10.5281/zenodo.25582314)

**Independent proteogenomic evaluation of RNase L-derived chimeric mRNA junctions across two orthogonal RNA sequencing technologies (`PRJNA510831` Illumina and `PRJNA1269731` Nanopore Direct RNA) and four paired human HLA-I immunopeptidomics cohorts (`PXD041578`, `PXD036559`, `PXD045265`, and `PXD009935`; `16,036` canonical 1% FDR peptides).**

- **Author:** Lucas Farias Rodrigues (`birnayt`), ORCID [0009-0006-5816-4771](https://orcid.org/0009-0006-5816-4771) | Correspondence: `research@birnayt.com`
- **Zenodo Archive (DOI):** [10.5281/zenodo.25582314](https://doi.org/10.5281/zenodo.25582314)
- **Manuscript:** [MANUSCRIPT.md](MANUSCRIPT.md) | [MANUSCRIPT.pdf](MANUSCRIPT.pdf)
- **License:** MIT (code); CC BY 4.0 (manuscript, figures, derived summary tables)
- **Prior companion audits:** Study 4A-v2 (`birnayt/io-sc-loco-benchmark`, [Zenodo 10.5281/zenodo.25548308](https://doi.org/10.5281/zenodo.25548308)), Study 4B-A (`birnayt/erfad-structural-audit`, [Zenodo 10.5281/zenodo.25575661](https://doi.org/10.5281/zenodo.25575661)), Study 4B-B (`birnayt/mc38-scrna-io-audit`, [Zenodo 10.5281/zenodo.25575724](https://doi.org/10.5281/zenodo.25575724)), and Study 6 (`birnayt/sc-audit`, [Zenodo 10.5281/zenodo.25582310](https://doi.org/10.5281/zenodo.25582310))

## Headline Findings

1. **RNA-level RNase L internal CDS religation replicates across labs and sequencing technologies:**
   - In **Burke et al. 2019** (`PRJNA510831`, A549 Illumina), `BOTH_UU_UA` CDS deletions filtered `±5 nt` around all-isoform exon boundaries (`mh <= 1`) are enriched **`170.00x`** in WT + poly(I:C) vs *RNASEL* KO + poly(I:C) and **`29.82x`** vs WT untreated, while non-RNase L controls stay flat (`1.15x`).
   - In **Karasik et al. 2026** (`PRJNA1269731`, A549 Nanopore Direct RNA, no reverse transcription), `BOTH_UU_UA` unique deletions (`mh <= 1`) are enriched **`5.92x`** in WT + 2-5A vs WT mock (non-RNase L control `0.92x`).
   - Exact-coordinate overlap between Burke WT-only `BOTH_UU_UA` (`n = 1,827`) and Nanopore DRS yields **`38`** shared junctions in WT + 2-5A (**`37`** exclusive to 2-5A) vs **`1`** in mock (`FTL`, `RPL27A`, `RPLP1`, `RPL10`, `RPLP0`, `SNF8`, `UQCRFS1`). Of `34/37` translatable core junctions, `20.6%` to `38.2%` produce IEDB NetMHCpan-EL strong binders (`<= 0.5%` rank) on the HLA-I alleles of the four tested cell lines.
2. **Zero validated RNase L chimeric HLA-I peptides across four human cohorts (`< 0.044%` pooled 95% Poisson upper bound):**
   - Searching `4,653` unique RNase L-dependent junction windows alongside the full `20,414`-entry canonical Swiss-Prot proteome, negative-control junctions, viral proteomes, and cRAP with Sage `0.14.6` (strict canonical competition, `I/L`-normalized isoform/altORF exclusion, and class-specific FDR) recovered **`16,036` canonical 1% FDR HLA-I peptides** (`6,880` from RNase L parent genes; `OAS1/2/3/OASL`, ISG, and viral epitopes verified in-spectrum in all four cohorts), but **`0` validated RNase L chimeric peptides** at class-specific FDR `<= 1%` or `<= 5%`.
   - Pooled 95% Poisson upper bound on detectable chimeric-to-canonical presentation from RNase L parent genes: **`< 0.044%`** (per-cohort bounds `0.098%` to `0.900%`).
3. **Forensic de novo MS2 auditing caught six high-scoring proteogenomic false-positive traps:**
   - Canonical competition trap (`DVFRDPALKR`, `RPL27`), non-junction linear altORFs (`LCHQRIFQR` in `SURF4`, `RPRAACMPR` in `VIM`), precursor outlier (`IEERKERLRKK`), exact `0.0000 Da` N-terminal `D<->Y` swap isomer of canonical `RPL23A` (`YDDALDVANKIG` vs `DYDALDVANKIG`), Asn deamidation (`DELVRTKT` vs canonical `RPS8` `NELVRTKT`), and an abundant, non-stress-induced `HLA-A3`-supertype peptide (`m/z 369.5973 z=3`) mis-assigned by both Sage (`KIHVLKLKK`, `RNL_FS_MACF1`) and the original authors' MaxQuant search (`VLKHLKLKK`, `SECISBP2`). Exhaustive 2,520-permutation de novo scoring (`+1.13 Da` shift control = `0/0` ions, `0.0%` TIC) resolves its rank `#1` sequence across four A549 and ECN90 spectra as `KLKHVLLKK` (`K-[I/L]-K-H-V-[I/L]-[I/L]-K-K`, `8/8 b`, `8/8 y`, `24.7%` to `33.5%` TIC), absent from UniProtKB (`154M`) and 6-frame GENCODE v44 (`252,835` transcripts).

## Figures

### Figure 1: Independent RNA-Level Replication (Burke 2019 Illumina and Karasik 2026 Nanopore DRS)
![Independent RNA-level replication](figures/fig1_rna_replication.png)

### Figure 2: Four-Cohort HLA-I Immunopeptidomics Screen and 95% Poisson Upper Bounds
![Four-cohort HLA-I immunopeptidomics results](figures/fig2_hlai_results.png)

### Figure 3: Forensic Resolution of High-Scoring Proteogenomic Traps
![Forensic resolution of proteogenomic traps](figures/fig3_forensic_traps.png)

### Figure 4: De Novo MS2 Audit of `m/z 369.5973` (`KLKHVLLKK` vs `KIHVLKLKK` and `VLKHLKLKK`)
![De novo MS2 evidence](figures/fig4_kihvlklkk_ms2.png)

## Repository Structure and Reproduction

- `MANUSCRIPT.md` / `MANUSCRIPT.pdf`: Full study report with methods, reference SHA-256 checksums, four-cohort results, forensic MS2 audits, and wet-lab follow-up recommendations.
- `results/summary_data/`: Verified RNA and MS2 JSON/TSV summary outputs (`all_cohorts_summary.json`, `burke_rna_summary.json`, `burke_ut_summary.json`, `ont_rna_summary.json`, `overlap37_iedb_presentability.json`, and scored candidate tables).
- `results/spectra/`: Spectral audit JSON and diagnostic MS2 plots.
- `figures/`: All four publication figures (`180 DPI` PNG).
- `scripts/`: Custom C split-junction and 6-frame scanners (`split_junction_finder.c`, `scan6f.c`, `scan6f_klkh.c`), RNA junction extraction, sharded Sage runner, class-specific FDR analyzer, figure generator (`make_figures.py`), PDF builder (`build_pdf.py`), and numerical consistency verifier (`verify_numbers.py`).

```bash
python3 scripts/verify_numbers.py
shasum -a 256 -c SHA256SUMS.txt
```
