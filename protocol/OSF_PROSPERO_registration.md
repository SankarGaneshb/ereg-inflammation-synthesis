# Protocol Registration Summary (OSF): Epiregulin (`EREG`) in Inflammatory Conditions

- **Title:** Epiregulin (`EREG`) in Rheumatoid Arthritis, Psoriasis, and Inflammatory Biomarker Research: A Systematic Scoping Review, Donor-Aware Single-Cell/Spatial Synthesis, and Confounder-Aware Specificity Evaluation
- **Registry Choice:** **Open Science Framework (OSF)** — scoped explicitly as a **PRISMA-ScR** scoping review and secondary computational transcriptomics synthesis. *(PROSPERO is not used because it generally excludes scoping reviews, mixed human+animal studies, and secondary in-silico single-cell/spatial modeling.)*
- **Baseline Reference:** Patent `AU2007323115A1` / `WO2008062359` (priority date 2006-11-20)
- **Window:** January 1, 2006 – December 2026
- **Screening & Conflict Resolution:**
  - Dual-reviewer title/abstract and full-text screening logged in `data/templates/prisma_scr_screening_log.csv` (`09_prisma_scr_tracker.py`).
  - Disagreements resolved by consensus or a third senior reviewer; exclusion reasons recorded per record (`Primary_Exclusion_Reason`, `Secondary_Exclusion_Reason`).
- **Evidence Mapping vs. Quantitative Synthesis & Appraisal:**
  - **Scoping Map:** All eligible human, animal, and in-vitro studies meeting PECO/PICO criteria are charted narratively.
  - **Risk of Bias (Separate from Evidence Certainty):** `QUADAS-2` (human diagnostic/biomarker), `ROBINS-I` (observational), `SYRCLE` (animal), and `InVitro_Checklist` (mechanistic) are appraised separately from `Overall_Evidence_Grade`.
  - **Quantitative Synthesis Eligibility:** Only unit-compatible, non-confounded studies with structured per-arm estimates and `Source_Locator` provenance (`02_analyze_ereg_synthesis.py`), plus donor-replicated scRNA-seq/spatial cohorts (`05`–`08`, `10`).
