# Independent Proteogenomic Evaluation of RNase L-Derived Chimeric mRNA Junctions Across Four Human HLA-I Immunopeptidomics Cohorts

**Author:** Lucas Farias Rodrigues (`birnayt`), ORCID [0009-0006-5816-4771](https://orcid.org/0009-0006-5816-4771)  
**Correspondence:** `research@birnayt.com`  
**Date:** 2026-12-23  
**Repository:** https://github.com/birnayt/rnasel-hlai-audit  
**Zenodo Archive (DOI):** [10.5281/zenodo.25582314](https://doi.org/10.5281/zenodo.25582314)  
**License:** MIT (code); CC BY 4.0 (manuscript, figures, derived summary tables)

## Abstract

Activation of the antiviral endoribonuclease RNase L by 2'-5'-oligoadenylate (2-5A) cleaves single-stranded mRNAs at `UN^N` (`UU`/`UA`) dinucleotides, and internal coding-sequence (CDS) cleavage fragments can undergo RNA religation into chimeric deletion junctions. Whether such RNase L-dependent chimeric mRNAs are translated and presented on human HLA class I (HLA-I) molecules remains an open question (formulated as Conjecture #26 in the Claude Conjectures catalog). Here we perform an independent two-stage audit: first re-deriving internal CDS deletions from two orthogonal public A549 RNA datasets (Illumina RNA-seq `PRJNA510831` and reverse-transcription-free Nanopore Direct RNA sequencing `PRJNA1269731`), and second screening `4,653` RNase L-dependent junction windows across four paired human HLA-I immunopeptidomics cohorts (`PXD041578`, `PXD036559`, `PXD045265`, and `PXD009935`) with strict canonical Swiss-Prot competition, `I/L`-normalized isoform and altORF exclusion, and class-specific false discovery rate (FDR) control. The RNA-level signal replicates robustly across laboratories and technologies (`170.00x` WT + poly(I:C) vs *RNASEL* KO in Illumina; `5.92x` WT + 2-5A vs mock in Nanopore Direct RNA; `37` exact shared 2-5A-exclusive junctions vs `1` in mock, with `20.6%` to `38.2%` predicted IEDB strong binders across the four cell lines). In contrast, despite recovering `16,036` canonical 1% FDR HLA-I peptides (`6,880` from RNase L parent genes) and confirming in-spectrum `OAS1/2/3/OASL`, interferon-stimulated gene (ISG), and viral positive controls in every cohort, we detect `0` validated RNase L-derived chimeric HLA-I peptides at class-specific FDR `<= 1%` or `<= 5%`, establishing a pooled 95% Poisson upper bound of `< 0.044%` (chimeric-to-canonical ratio from parent genes; per-cohort bounds `0.098%` to `0.900%`). Forensic de novo MS2 auditing resolved six high-scoring decoy and isobaric traps, including an exact `0.0000 Da` N-terminal `D<->Y` swap isomer of canonical `RPL23A` (`YDDALDVANKIG` vs `DYDALDVANKIG`) and an abundant, non-stress-induced `HLA-A3`-supertype peptide (`m/z 369.5973 z=3`) mis-assigned by both Sage (`KIHVLKLKK`) and the original authors' MaxQuant search (`VLKHLKLKK`), whose rank `#1` de novo sequence across 2,520 permutations is `KLKHVLLKK`.

## 1. Executive Summary of Forensic Traps

Six high-scoring candidates surfaced during proteogenomic screening and would have generated false-positive discovery claims without canonical competition, altORF filtering, and exhaustive de novo MS2 auditing:

1. **`DVFRDPALKR`** (`PXD041578`, hyperscore `65.66`): canonical `RPL27`, eliminated by sharded canonical competition.
2. **`LCHQRIFQR` (`SURF4`) and `RPRAACMPR` (`VIM`)** (`PXD041578`, `32.77` to `33.67`): non-junction-spanning linear downstream altORFs excluded by `gencode_v44_utr_alt_prot.fasta`.
3. **`IEERKERLRKK` (`EIF3A`)** (`PXD045265`, `42.42`): `+8.06 ppm` precursor outlier, `8.9%` TIC, IEDB best rank `17%`, scored below decoy `QVIGVVAAVK` (`43.50`).
4. **`YDDALDVANKIG` (`RNL_INFRAME_RPL23A_433_451_r1`)** (`PXD045265` 12 to 14-mer sensitivity run, `53.09`): exact `0.0000 Da` N-terminal `D<->Y` dipeptide-swap isomer of canonical `RPL23A` `DYDALDVANKIG` (`a2+ 251.10`, `b2+ 279.10`, `y10+ 1015.54`; `b1` and `y11` absent; IEDB rank `43%` to `100%`).
5. **`DELVRTKT` (`RNL_INFRAME_RPS8_298_319_r1`)** (`PXD009935`, `34.86`): spontaneous Asn deamidation (`+0.9840 Da`, `N->D`) of canonical `RPS8` `NELVRTKT`.
6. **`KIHVLKLKK` (`RNL_FS_MACF1_15849_15889_r1`)** (`PXD009935` A549 `47.00` and `PXD045265` ECN90 `33.04`): exhaustive 2,520-permutation de novo auditing (`+1.13 Da` shifted-mass negative control = `0/0` ions, `0.0%` TIC) proved that both Sage (`KIHVLKLKK`, rank `#29` to `#56`, missing `y4/y5/y6`) and the original Javitt et al. (2019) MaxQuant search (`VLKHLKLKK` from `SECISBP2`, `score = 105.39`, `PEP = 0.0215`, rank `#540` to `#749`, `5.9%` to `12.7%` TIC) mis-assigned an abundant (`3.06` to `3.36 x 10^8` TIC, top `0.5%`), non-stress-induced (`5/6` A549 runs: `2/3` untreated and `3/3` TNF+IFN-gamma; absent in Calu-3 and A375) `HLA-A3`-supertype (`A*30:01`/`A*03:01`) ligand whose rank `#1` de novo sequence is `KLKHVLLKK` (`K-[I/L]-K-H-V-[I/L]-[I/L]-K-K`, `8/8 b`, `8/8 y`, `24.7%` to `33.5%` TIC). Separately, `RQEPPPAA` (`CTRL_NONRNL_GSR_158_173_r1`, `mh = 4` negative control) replicated across `5/6` A549 biological runs (UT + TNF+IFN-gamma, `TIC = 51.8%`, `+1.13 Da` shift = `0/0`), confirming that A549 presents unannotated endogenous ligands unrelated to RNase L.

## 2. Independent RNA-Level Replication

Because the conjecture dossier does not publish individual candidate junction sequences, we independently re-derived CDS-internal deletions (`4` to `400 nt`, `>= 14 nt` flanks, `<= 1` mismatch per flank, `±5 nt` gene-level all-isoform exon-boundary filtered against `MANE.GRCh38.v1.5` and GENCODE v44) from raw public RNA-seq and direct RNA sequencing datasets (all `.sra` files MD5-verified against AWS Open Data and deleted post-extraction).

![Independent RNA-level replication of RNase L CDS deletions](figures/fig1_rna_replication.png)

### 2.1 Burke et al. 2019 (`PRJNA510831`, A549 75-bp SE Illumina)

A custom C split-junction scanner (`scripts/split_junction_finder.c`) processed seven runs: WT + poly(I:C) (`SRR8356477`, `SRR8356478`, `SRR8356479`; `28,849,299` pooled colinear reads), *RNASEL* KO + poly(I:C) (`SRR8356471`, `SRR8356472`, `SRR8356473`; `50,817,595` pooled colinear reads), and WT untreated (`SRR8356474`; `15,644,417` colinear reads).

| Motif class (CDS, ±5 nt exon-filtered) | WT + poly(I:C) (all / mh<=1 per M) | WT untreated (all / mh<=1 per M) | RNASEL KO + poly(I:C) (all / mh<=1 per M) | WT vs KO FC (all / mh<=1) | WT vs UT FC (mh<=1) |
| - | - | - | - | - | - |
| **`BOTH_UU_UA`** (canonical RNase L) | 1,847 (`64.02`) / 770 (`26.69`) | 124 (`7.93`) / 14 (`0.90`) | 244 (`4.80`) / 8 (`0.16`) | **13.34x / 170.00x** | **29.82x** |
| **`ONE_UG`** (minor RNase L motif) | 1,005 (`34.84`) / 924 (`32.03`) | 83 (`5.31`) / 63 (`4.03`) | 71 (`1.40`) / 46 (`0.91`) | **24.94x / 35.39x** | **7.95x** |
| **`CONTROL_NONRNL`** (negative control) | 544 (`18.86`) / 203 (`7.04`) | 320 (`20.46`) / 196 (`12.53`) | 844 (`16.61`) / 310 (`6.10`) | 1.14x / 1.15x (flat) | 0.56x |
| **`OTHER`** (1-cut) | 1,233 (`42.74`) / 657 (`22.77`) | 620 (`39.63`) / 332 (`21.22`) | 1,108 (`21.80`) / 407 (`8.01`) | 1.96x / 2.84x | 1.07x |

WT-only junction sets (absent from *RNASEL* KO and WT UT) contained `1,827` `BOTH_UU_UA` junctions (`105` with `>= 2` reads; `770` with `mh <= 1`) and `1,000` `ONE_UG` junctions. Negative-control sets contained `1,310` `CTRL_NONRNL` and `244` `CTRL_RLKO` junctions.

### 2.2 Karasik et al. 2026 (`PRJNA1269731`, A549 Nanopore Direct RNA, No RT)

Reads were aligned with `minimap2 2.31-r1302 -x splice -u f --splice-flank=no -G 500 -k 13 -w 5 --secondary=no` against `mane_v44_cds.fa`: `SRR33793356` (WT + 2-5A, `3,926,076` primary alignments) vs `SRR33793357` (WT mock, `3,531,034` primary alignments).

| Motif class (CDS, ±5 nt exon-filtered) | WT + 2-5A (all / uniq mh<=1) | WT mock (all / uniq mh<=1) | FC (all / uniq mh<=1) |
| - | - | - | - |
| **`BOTH_UU_UA`** | 1,643 / 579 | 484 / 88 | **3.05x / 5.92x** |
| **`ONE_UG`** | 972 / 816 | 325 / 249 | **2.69x / 2.95x** |
| **`OTHER`** | 10,152 / 6,830 | 9,081 / 6,026 | 1.01x / 1.02x (flat) |
| **`CONTROL_NONRNL`** | 19,042 / 14,852 | 18,734 / 14,558 | 0.91x / 0.92x (flat) |

Exact-coordinate overlap with Burke 2019 WT-only `BOTH_UU_UA` (`n = 1,827`) yielded `38` shared junctions in WT + 2-5A (`37` exclusive to 2-5A; `13` in-frame, `13` `mh <= 1`) vs `1` in WT mock. Top overlapping parent genes include `FTL`, `RPL27A`, `RPLP1`, `RPL10`, `RPLP0`, `SNF8`, and `UQCRFS1`.

IEDB NetMHCpan-EL 9-mer presentability across the `34/37` translatable core overlap junctions (`237` strictly junction-spanning 9-mers, `results/summary_data/overlap37_iedb_presentability.json`):

- Calu-3: `7/34` (`20.6%`) strong (`<= 0.5%`), `21/34` (`61.8%`) weak (`<= 2.0%`)
- A375: `9/34` (`26.5%`) strong, `20/34` (`58.8%`) weak
- ECN90: `12/34` (`35.3%`) strong, `22/34` (`64.7%`) weak
- A549: `13/34` (`38.2%`) strong, `24/34` (`70.6%`) weak

The RNA-derived chimeric peptide pool is therefore biologically real, *RNASEL*- and 2-5A-dependent, reverse-transcription-artifact-free, and computationally presentable on the HLA-I alleles of all four cell lines.

## 3. Proteogenomic Database, Search Design, and Controls

- **Target/decoy database (`study7_v2`):** The canonical human Swiss-Prot proteome (`20,414` entries, `uniprot_human_sp_canon.fasta`) was searched in 10 memory-safe unspecific 8 to 11-mer shards with Sage `0.14.6` (P1/P-omega-preserving pseudo-reversed decoys) and globally merged by `hyperscore` with canonical proteins winning ties. The extra shard (`extra_v2.fasta`, `9,174` targets) comprised `5,299` RNase L junctions collapsed to `4,653` unique translation windows (Burke WT-only union ONT 2-5A-only), `2,716` `CTRL_NONRNL` microhomology/non-RNase L control junctions, `227` `CTRL_RLKO` junctions, `1,444` viral proteins (`influenza_a_h3n2.fasta`, `iav_fukui2004.fasta`, `reovirus_t3d.fasta`), and `134` curated UniProt cRAP contaminants (`crap.fasta`).
- **Post-search strict exclusion (`scripts/analyze_sage_fdr.py`):** Exact `I->L`-normalized removal of any hit matching `uniprot_human_sp_isoforms.fasta` (`42,545` reviewed canonical + isoforms), `gencode_v44_all_cds_prot.fasta` (`110,962` transcripts), `gencode_v44_utr_alt_prot.fasta` (`78,302` 5'UTR/3'UTR/+1/+2 alt-frame ORFs), viral proteomes, or cRAP, paired with strict `spans_junction = True` enforcement.
- **Class-specific FDR:** Computed separately per non-canonical group (`RNL_INFRAME`, `RNL_FS`, `CTRL_NONRNL`, `CTRL_RLKO`) using both finite-sample conservative `q_cls_p1 = (d + 1) / max(1, t)` and raw `q_cls_raw = d / t`.
- **Cohort selection rationale:** No public human HLA-I immunopeptidomics study with *RNASEL* KO or direct 2-5A stimulation exists in PRIDE, MassIVE, or Europe PMC. We selected four orthogonal paired IFN/dsRNA/viral cohorts covering distinct laboratories, HLA-I supertypes, and instruments, verifying in-spectrum OAS/ISG and viral positive controls directly in every cohort.

### Reference File SHA-256 Checksums

| Reference file | SHA-256 |
| - | - |
| `uniprot_human_sp_isoforms.fasta` | `d0100c8da86ebcb4d0d05417c34c14d835f87ea87bdf1eaf18003af366ef9b33` |
| `uniprot_human_sp_canon.fasta` | `0444b7cf4f4ddca5467aee7e2d86d45fcf440a9a879c791ecfc4cc186ac0b3d7` |
| `gencode_v44_all_cds_prot.fasta` | `642046dd27a57b55c07c2efaea8c0c7936709420a9263e25184c87d5add29f9d` |
| `gencode_v44_utr_alt_prot.fasta` | `4599dd697a3e43dd77ec15b847af566bafbeaa9eb4fbcf813ce060c213ef5b87` |
| `crap.fasta` | `720633525e7fc22c204706e4c88925c56865864a3717156d89cad42e5a3fb8ab` |
| `extra_v2.fasta` | `e45db97fb2a07b383d668dcd9a43c53f8fa033ef4f93c60edc21ff7c6607d637` |
| `junc_meta_v2.json` | `e7f6f08e296ebca8f06759dfed180837ce0a10b89799fc594b2bbec23af2faa7` |
| `rnl_wt_only_both_uu_ua.tsv` | `3584875dbd1df2f4db7169e472d9f6064f95293f790b346cf9605fb74a1ba6eb` |
| `ont_25a_only_both_uu_ua.tsv` | `70fd349fe5cdc79ce1b7a54f967cab15df36a454fe8e9deb2588b19f0cbb15f7` |

## 4. Four-Cohort HLA-I Immunopeptidomics Results

![Four-cohort HLA-I immunopeptidomics results](figures/fig2_hlai_results.png)

| Cohort | Cell / Condition | Canon 1% FDR peps (PSMs) | Canon 1% floor | RNL parent genes (peps) | Core 27 ov genes (peps) | In-spectrum OAS / ISG | RNL_INFRAME max T/D (`rem T/D`) | RNL_FS max T/D (`rem T/D`) | CTRL_NONRNL max T/D (`rem T/D`) | `q_p1 <= 0.01` / `<= 0.05` | 95% Poisson UB |
| - | - | - | - | - | - | - | - | - | - | - | - |
| **`PXD041578`** | Calu-3 +/- H3N2 (reps 1, 2) | 2,424 (`16,281`) | 39.01 | 664 (`1,082`) | 12 (`23`) | `OAS1, OASL`; ISG `226` vs `70`; H3N2 HA `VYRDEALNNRF` (`44.10`, `+0.96 ppm`) | 29.29 / 30.90 (`8/10`) | 29.00 / 30.50 (`14/20`) | 31.41 / 31.91 (`7/13`) | `0 / 0` | **< 0.277%** |
| **`PXD036559`** | A375 Reo+Palb vs Basal (TMTpro F1+F2) | 759 (`1,396`) | 38.24 | 260 (`333`) | 6 (`8`) | `OAS3` + 7 ISGs; 43 Reo T3D PSMs (`max = 57.98`, med FC `2.48x`/`2.66x`) | 27.94 / 31.29 (`6/8`) | 27.18 / 27.42 (`6/9`) | 26.12 / 30.47 (`3/12`) | `0 / 0` | **< 0.900%** |
| **`PXD045265`** | ECN90 beta-cell R1 Basal vs IFN-alpha | 7,326 (`12,194`) | 39.17 | 1,164 (`3,062`) | 22 (`76`) | `OAS1/2/3/OASL` + 24 ISGs (`160` vs `31`, `5.16x`) | 36.87 / 38.12 (`16/31`) | 42.42 / 43.50 (`24/35`) | 29.76 / 37.95 (`19/37`) | `0 / 0` | **< 0.098%** |
| **`PXD009935`** | A549 UT1 vs TNF-alpha+IFN-gamma1 | 5,527 (`11,497`) | 40.81 | 1,167 (`2,403`) | 14 (`42`) | `OAS1/2/3/OASL` + 25 ISGs (`179` vs `16`, `11.2x`) | 34.86 / 32.50 (`17/15`) | 47.00* / 37.61 (`24/36`) | 39.63* / 38.98 (`12/26`) | `0 / 0` | **< 0.125%** |
| **Pooled (4 cohorts)** | Non-deduped sum | **16,036** (`41,368`) | n/a | **`6,880`** | **149** | All 4 OAS active | n/a | n/a | n/a | **`0 / 0`** | **< 0.044%** |

*Both top hits in `PXD009935` (`KIHVLKLKK` in `RNL_FS` and `RQEPPPAA` in `CTRL_NONRNL`) were subjected to exhaustive forensic de novo auditing (Section 5). In `PXD036559`, the 19 raw `RNL_*` target PSMs showed median TMTpro fold-changes of `1.15x` (IP1) and `1.06x` (IP2), lower than the bulk channel medians (`1.27x` and `1.48x`), compared with `2.48x` and `2.66x` for Reovirus T3D epitopes.

### 4.1 Sensitivity Check: 12 to 14-mers with N-Terminal Acetylation and Met Oxidation

We also searched 12 to 14-mers with variable N-terminal acetylation and Met oxidation against `extra_v2.fasta` (omitting canonical 12 to 14-mer competition to create an intentionally permissive upper-sensitivity check):

- **`PXD041578` (`pxd041578_sens_12_14`):** `0` hits at `q_p1 <= 0.05`; `RNL_INFRAME` max target `34.87` vs decoy `39.38` (`21/45`); `RNL_FS` `33.57` vs `33.50` (`30/55`).
- **`PXD045265` (`pxd045265_sens_12_14`):** `0` hits at `q_p1 <= 0.05`; `RNL_FS` `36.84` vs `38.88` (`137/211`). The single `RNL_INFRAME` outlier (`YDDALDVANKIG`, `53.09`, `index = 15120`, `Basal_even.mgf`) was forensically resolved as a canonical `RPL23A` swap isomer (Section 5.1).

## 5. Forensic Resolution of High-Scoring Traps and Unannotated Ligands

![Forensic resolution of proteogenomic traps](figures/fig3_forensic_traps.png)

### 5.1 `YDDALDVANKIG` (`RNL_INFRAME_RPL23A_433_451_r1`): Exact Dipeptide-Swap Isomer

In the permissive 12 to 14-mer `PXD045265` sensitivity run, `YDDALDVANKIG` scored `53.09` (`+0.19 ppm`, `Basal_even.mgf`, `index = 15120`, scan `26471`, `m/z = 647.3196`) and `51.57` (`0.00 ppm`, IFN-alpha). Fragment-ion inspection proves it is canonical `RPL23A` `DYDALDVANKIG` (`Delta mass = 0.0000 Da`, N-terminal `D<->Y` swap): shared `a2+ = 251.1035` (`100%` base peak), `b2+ = 279.0986`, and `y10+ = 1015.5438` dominate the spectrum, whereas both discriminating ions (`b1` and `y11`) are absent. Canonical `RPL23A` contributes 79 PSMs in the dataset (including `YDALDVANKIG` in `Basal_even.mgf` at `51.13`), and `YDDALDVANKIG` is non-binding across all 6 ECN90 HLA-I alleles (IEDB rank `43%` to `100%`).

### 5.2 `KIHVLKLKK` (`RNL_FS_MACF1_15849_15889_r1`) vs `VLKHLKLKK` (`SECISBP2`) vs `KLKHVLLKK`

![De novo MS2 evidence for KLKHVLLKK vs KIHVLKLKK and VLKHLKLKK](figures/fig4_kihvlklkk_ms2.png)

`KIHVLKLKK` (`ENST00000564288.6:15849-15889`, `del = 40 nt`, `TT^AG ... TA^GA`, `mh = 0`, supported by 1 read in Burke WT + poly(I:C) r1 only; 0 in WT r2/r3, UT, KO, and ONT 2-5A) yielded `hyperscore = 47.00` (`+0.11 ppm`) in `PXD009935` (`Seq51737 scan = 4258`) and `33.04` (`+1.21 ppm`) in `PXD045265` (`R1_INFa_even scan = 8612`), and was predicted to bind `HLA-A*30:01` (`0.03%`) and `HLA-A*03:01` (`0.05%`). Querying `PXD009935` `MaxQuant_Output.zip` (`msmsScans.txt`, all 6 biological replicates) revealed the same precursor cluster (`m/z 369.5973 z=3`, `553.8922 z=2`, `1106.7772 z=1`, `RT 12.2` to `13.4 min`) in `5/6` A549 runs (`3/3` TNF+IFN-gamma: `1.87` to `3.36 x 10^8` TIC; `2/3` UT: `1.24` to `1.50 x 10^8` TIC, top `0.506%` of all `58,885` scans in `Seq51737`, roughly `2.2x` stim/UT ratio vs `3.2x` bulk HLA-I shift), plus a co-eluting `-K` (`-128.0950 Da`) 8-mer ion (`326.8989 z=3`, `RT 12.645 min`) in all 5 runs. Both ions are absent from Calu-3 (`0/4` runs) and A375 (`0/2` runs), consistent with `HLA-A3`-supertype specificity (`A*30:01` in A549, `A*03:01` in ECN90).

Checking the original authors' `MaxQuant_Output.zip` (`msms.txt` and `peptides.txt`) showed that MaxQuant forced `Seq51737 scan = 4262` and `Seq51739 scan = 4009` onto canonical `SECISBP2` (`Q96T21`) `VLKHLKLKK` (`score = 105.39`, `PEP = 0.0215`). We therefore ran an exhaustive 2,520-permutation de novo solver over composition `K4 (I/L)3 H1 V1` with a `+1.13 Da` shifted-mass negative control (`0/0` ions, `0.0%` TIC across every tested spectrum):

| Spectrum | `KLKHVLLKK` (`#1` of 2,520) | `KIHVLKLKK` (`RNL_FS_MACF1`) | `VLKHLKLKK` (`SECISBP2`, MaxQuant) | `+1.13 Da` shift control |
| - | - | - | - | - |
| A549 `Seq51737 scan=4258` (`z=3`, `3.27e7`) | **`b=7/8, y=8/8, 30.2%`** (rank `#2`* / `#1` TIC `30.2%`) | `b=8/8, y=5/8, 23.8%` (rank `#56`; misses `y4/y5/y6`) | `b=6/8, y=3/8, 8.6%` (rank `#616`) | `0/0, 0.0%` |
| A549 `Seq51737 scan=4262` (`z=2`, `2.12e6`) | **`b=8/8, y=8/8, 33.5%`** (rank **`#1`**) | `b=8/8, y=5/8, 29.8%` (rank `#29`; misses `y4/y5/y6`) | `b=5/8, y=3/8, 12.7%` (rank `#686`) | `0/0, 0.0%` |
| A549 `Seq51737 scan=4304` (`z=1`, `4.35e5`) | **`b=8/8, y=5/8, 29.1%`** (rank **`#1`**) | `b=7/8, y=2/8, 23.7%` (rank `#36`) | `b=5/8, y=0/8, 20.6%` (rank `#749`) | `0/0, 0.0%` |
| ECN90 `R1_INFa_even scan=8612` (`z=3`, `5.15e5`) | **`b=6/8, y=7/8, 24.7%`** (rank **`#1`**, `+1.7` to `+4.4 ppm`) | `b=6/8, y=4/8, 21.9%` (rank `#37`; misses `y4/y5/y6`) | `b=3/8, y=3/8, 5.9%` (rank `#540`) | `0/0, 0.0%` |

*On `scan = 4258`, `KLKHVLLKK` ranks `#1` by TIC (`30.17%`) and `#2` by coverage tuple (`15/16`, `23` ions vs `KKLHVLLKK` `15/16`, `24` ions, `28.14%`). `KIHVLKLKK` shares `b1, b2, b6, b7, b8, y1, y2, y3, y7, y8` with `KLKHVLLKK`, and internal `-K` losses from `b4/b5/b6` of `KLKHVLLKK` generate `379.245` (`LKH`), `478.314` (`LKHV`), and `591.398` (`LKHVL`), matching `b3/b4/b5` of `KIHVLKLKK`. Meanwhile, `y4+ = 501.3759` (`21.0%`, `+0.1 ppm`), `y5+ = 600.444` (`7.4%`), and `y6+ = 737.503` (`10.4%`) are uniquely explained by `KLKHVLLKK` (and `KLKHVLKLK`), not `KIHVLKLKK` or `VLKHLKLKK`.

Database and origin checks on `KLKHVLLKK` and `KIHVLKLKK` returned `0` exact hits in `uniprotkb` (`154,263,579` sequences, all species, EBI BLASTP `2.16.0+` `PAM30`), `uniprotkb_human` (`349,203` sequences), `uniprotkb_swissprot` (`576,073` sequences), and 6-frame `I == L` C scans (`scripts/scan6f.c`, `scripts/scan6f_klkh.c`) of all `252,835` GENCODE v44 transcripts. `NUP210L` (`Q5VU65`, `KIHVLKLNK`, 8/9 match) lacks an `N547K` variant in gnomAD/COSMIC and is testis-specific. `MACF1` (`Q9UPN3`, `KIHVLKLD`, 7/9 match) has no nearby `KK` for cis-splicing (nearest offsets `-144` and `+157` aa). `HMMR` (`O75330`, `KIKHVVKLK`, `+14.01565 Da` somatic COSMIC `COSV105912016`) lacks precursor scans in `PXD009935` and cannot explain `y2+ = 275.208` (`KK`) or `b7+ = 832.577` (`KLKHVLL`). The co-eluting 8-mer `326.8989 z=3` (`Seq51737 scan = 4314`, `n_peaks = 429`) ranks `KIHVLKLK` (`b = 7/7, y = 7/7, 16.1%`, `SHIFT+1.13 = 0/0`) tied with `KLHVLLKK` (`16.0%`), ahead of `KLKHVLLK` (`13.6%`). Because both 9-mer and 8-mer remain abundant in untreated cells, they are not counted as validated RNase L hits and are reported transparently as an open `HLA-A3`-supertype proteogenomic anomaly.

### 5.3 `RQEPPPAA` (`CTRL_NONRNL_GSR_158_173_r1`, `mh = 4` Negative Control)

A549 `Seq51737 scan = 7531` (`m/z 433.2300 z=2`, `RT 20.00 min`, `TIC = 2.54e7`, top `9.9%`) matches `RQEPPPAA` (`b = 6/7, y = 4/7, TIC = 51.8%`, `SHIFT+1.13 = 0/0`, `b6++ = 353.1874` at `37.9%` / `-0.2 ppm`, `y3_PAA = 258.145` at `4.4%`, `y2_PA` and `y3_APA` absent), outperforming `RFNG` alt-frame `RQEPPAPA` (`44.0%`), `APDRAPPAA` (`51.6%`, decoy), and `CTF1` `GPRAEPPAA` (`50.5%`). It appears in `5/6` A549 biological runs (UT + TNF+IFN-gamma) and is absent from Calu-3 (`0/4`) and A375 (`0/2`). Because `GSR:158-173` is an `mh = 4` non-RNase L microhomology deletion (`Delta QPQGP` 15-nt slip in `P00390`, `RQEPQPQGPPPAA -> RQEPPPAA`), it provides an independent demonstration that A549 presents unannotated endogenous ligands absent from UniProtKB and GENCODE v44.

### 5.4 `DELVRTKT` (`RNL_INFRAME_RPS8_298_319_r1`)

Single PSM in `PXD009935` (`Seq51737 scan = 13751`, `hyperscore = 34.86`, below decoy `37.61`): canonical `RPS8` contains `NELVRTKT` (`ENST00000396651.8`), identifying `DELVRTKT` (`+0.9840 Da`, `b2+ = 12.6%`) as spontaneous Asn deamidation (`N->D`).

## 6. Limitations and Recommended Next Steps

- **Absence of direct 2-5A or *RNASEL* KO HLA-I MS datasets:** The four public cohorts capture physiological dsRNA, viral, and IFN triggers with verified in-spectrum `OAS1/2/3/OASL` and viral antigen presentation, but cannot isolate acute peak 2-5A-driven RNase L activation (typically 2 to 6 h post-stimulation).
- **Sensitivity boundary:** The pooled 95% Poisson upper bound (`< 0.044%`) applies to detectable unmodified 8 to 11-mer chimeric peptides from the `4,653` Burke union ONT RNase L deletion windows in DDA immunopeptidomics. Transient, sub-stoichiometric, PTM-modified, or longer chimeric peptides below the DDA sensitivity floor are not excluded.
- **Concrete follow-up experiments:**
  1. Synthesize heavy peptide standards for `KLKHVLLKK`, `KKLHVLLKK`, `KIHVLKLKK`, and `VLKHLKLKK` for retention-time and MS2 mirror matching against A549 and ECN90 eluates, and search T2T-CHM13 / 6-frame `hg38` / proteasomal cis-splicing databases.
  2. Query deep `PRJNA1021271` (Karasik 2024, WT vs *RNASEL* KO +/- 2-5A/poly(I:C)) for RNA support at `MACF1:15849-15889` and `GSR:158-173`.
  3. Perform matched A549 WT vs *RNASEL* KO +/- 2-5A (4 h) HLA-I immunopeptidomics with targeted parallel reaction monitoring (PRM) on the `37` Burke intersect ONT core overlap junctions (`FTL`, `RPL27A`, `RPLP1`, `RPL10`, `RPLP0`, `SNF8`, `UQCRFS1`).
