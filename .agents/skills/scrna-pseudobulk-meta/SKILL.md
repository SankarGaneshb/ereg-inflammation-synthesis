---
name: scrna-pseudobulk-meta
description: >-
  Project workflow and statistical guardrails for donor-aware scRNA-seq/spatial
  pseudo-bulk differential expression, EREG/AREG ratio analysis, and random-effects
  meta-analysis in ereg-inflammation-synthesis (scripts 03-08, 10).
---

# Donor-Aware scRNA-seq & Meta-Analysis (`ereg-inflammation-synthesis`)

Use this skill whenever downloading GEO cohorts, building `.h5ad` files, or running/modifying `scripts/python/03`–`08` and `10`.

## Core Statistical Rules (Issues `#2`, `#4`, `#8`)
1. **Donor/Sample Is the Biological Replicate:**
   - Never treat individual cells as independent biological replicates for disease-vs-control p-values (`04_scanpy_ereg_stats.py` is descriptive-only).
   - Aggregate raw counts by `donor_id × condition × cell_type` (preserving `batch` and `tissue`).
   - Increasing cells per donor must **never** shrink standard errors or inflate `n_donors`.
2. **Paired vs. Unpaired Designs:**
   - Explicitly distinguish paired cohorts (e.g., `GSE294957` matched `Lesional` vs. `Non_Lesional` skin) from unpaired cohorts (e.g., `GSE348409` `PsA` vs. `Healthy`, `GSE347797` `RA` vs. `Healthy`). Never silently pool paired arms as independent samples.
3. **Gene & Expression Source Resolution:**
   - Check `EREG` (`ENSG00000124882`, `ENSMUSG00000029377`, `Ereg`, `EPR`) and `AREG` (`ENSG00000109321`, `ENSMUSG00000029378`, `Areg`) in `adata.raw` (raw counts) before `adata.X`.
   - When building `.h5ad` from 10x multiome (e.g., `GSE294957`), filter `features.tsv.gz` to `Gene Expression` before creating `AnnData`.
4. **Estimand & Small-`k` Discipline:**
   - Declare the exact estimand (`log2_fc` vs. `log_ratio_of_means` for `EREG/AREG`) and verify unit/assay compatibility before pooling.
   - Apply Benjamini–Hochberg FDR to **sorted** p-values (`q >= p`, monotonic).
   - Flag small-`k` (`k < 5` / `k < 10`) meta-analyses explicitly: do not over-interpret `I²`, `tau²`, or publication-bias tests.
5. **Reproducibility:**
   - Record random seeds, CLI arguments, commit SHA, package versions, and input file checksums in `run_manifest.json`.
