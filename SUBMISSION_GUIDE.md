# Archiving and Preprint Submission Guide (`rnasel-hlai-audit`)

- **Author:** Lucas Farias Rodrigues (`birnayt`), ORCID `0009-0006-5816-4771`, `research@birnayt.com`
- **Archival and preprint channels:** **Zenodo** (versioned DOI for code, verified summary tables, figures, and manuscript PDF) and **Preprints.org** (open preprint dissemination).

## Pre-Submission Checklist

1. Run automated verification from repository root:
   ```bash
   python3 scripts/verify_numbers.py
   shasum -a 256 -c SHA256SUMS.txt
   ```
2. Tag GitHub release `v1.0.0` (`birnayt/rnasel-hlai-audit`) with `MANUSCRIPT.pdf` and `SHA256SUMS.txt` attached.
3. Deposit release tarball + `MANUSCRIPT.pdf` on **Zenodo** (MIT code / CC BY 4.0 manuscript and figures; ORCID `0009-0006-5816-4771`).
4. Submit `MANUSCRIPT.pdf` to **Preprints.org** (Category: Bioinformatics / Computational Biology), linking the Zenodo DOI and `https://github.com/birnayt/rnasel-hlai-audit`.
