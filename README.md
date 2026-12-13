# Epiregulin (`EREG`) in Rheumatoid Arthritis, Psoriasis, and Inflammatory Biomarker Research

A reproducible **PRISMA-ScR** scoping review, donor-aware single-cell/spatial transcriptomics, and random-effects meta-analysis repository evaluating **epiregulin (`EREG`)** across **rheumatoid arthritis (RA)**, **psoriasis (PsO/PsA)**, and **inflammatory biomarker research** (2006–2026).

## Structure
- `protocol/`: OSF scoping-review registration summary, database search strings, QUADAS-2 & SYRCLE rubrics, and oncology confounder framework.
- `data/templates/ereg_extraction_template.csv`: Structured per-arm extraction schema (`Arm1_*`, `Arm2_*`, `Unit`, `Source_Locator`, `Source_Quantitative_Quote`) with fail-closed validation (`01`, `02`).
- `data/templates/prisma_scr_screening_log.csv`: PRISMA-ScR screening log and flow diagram generator (`09`).
- `scripts/python/`:
  - `ereg_common.py`: Shared NB GLM, REML + modified Hartung–Knapp pooling, sorted BH FDR, and `run_manifest.json` provenance helpers.
  - `01_validate_ereg_review.py` & `02_analyze_ereg_synthesis.py`: Schema validation, RoB traffic-light plot, and structured per-arm synthesis (quarantining ambiguous/mixed-unit rows).
  - `03_geo_scanpy_ereg_pipeline.py`: NCBI GEO `esummary` + `GEOparse` candidate discovery and `AnnData` `EREG` summarization.
  - `04_scanpy_ereg_stats.py`: **Descriptive-only** cell-level summaries (no cell-level inferential p-values).
  - `05_scanpy_ereg_pseudobulk.py`: **Donor-aware** count-based Negative Binomial GLM (`offset(log(library_size))`, `--design unpaired|paired`).
  - `06_scanpy_ereg_meta_forest.py`, `07_scanpy_ereg_meta_loo.py`, `08_scanpy_ereg_meta_re_vs_fe.py`: REML + modified Hartung–Knapp (default) or DerSimonian–Laird meta-analysis, LOO sensitivity, and subgroup `Q_between` tests.
  - `10_scanpy_ereg_areg_ratio.py`: Donor-level `EREG/AREG` ratio specificity analysis.
- `scripts/r/`: Evidence-gated `CellChat` (`01`) and `NicheNet` (`02`) workflows (inferred communication hypotheses, not experimental proof).
- `tests/`: Deterministic `pytest` numerical and schema regression suite.

## Inferential Unit & Limitations
- **Biological replicate:** Donor/sample (`donor_id`), never individual cells (`n_cells`). Increasing cells per donor does not inflate sample size or shrink standard errors.
- **Small-`k` meta-analysis:** When `k < 5`, heterogeneity (`I²`, `tau²`) is imprecise and publication-bias tests are not reliable; REML + modified Hartung–Knapp is used by default.

## Reproducible Verification
```powershell
pip install -r requirements.txt
pytest tests/test_statistics_and_extraction.py -v
Rscript scripts/r/01_cellchat_ereg_spatial.R --test-fixture
Rscript scripts/r/02_nichenet_ereg_targets.R --test-fixture
```
Every Python script emits `run_manifest.json` in `--out-dir` with git SHA, package versions, CLI parameters, and SHA-256 input checksums.
