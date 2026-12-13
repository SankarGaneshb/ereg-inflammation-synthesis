---
name: prisma-evidence-extraction
description: >-
  Project workflow and provenance rules for PRISMA-ScR screening, structured
  study data extraction, QUADAS-2/SYRCLE risk-of-bias appraisal, and oncology
  confounder filtering in ereg-inflammation-synthesis (scripts 01, 02, 09, protocol/).
---

# PRISMA-ScR Screening & Structured Extraction (`ereg-inflammation-synthesis`)

Use this skill whenever updating `protocol/`, editing `data/templates/*.csv`, or running/modifying `scripts/python/01`, `02`, or `09`.

## Core Evidence & Provenance Rules (Issues `#3`, `#7`, `#9`)
1. **No Free-Text Numeric Averaging (`#3`):**
   - Never compute analytical means by scraping and averaging arbitrary numbers from prose (`EREG_Quantitative_Values`).
   - Use typed per-arm fields (`Arm1_Group`, `Arm1_N`, `Arm1_Stat_Type`, `Arm1_Estimate`, `Arm1_Dispersion`, `Arm2_*`, `Unit`) and retain `Source_Locator` (page/table/figure) plus the verbatim quote.
   - Quarantine mixed-unit, range-only, or ambiguous records into `quarantined_extractions.csv` for manual review.
2. **CSV Formatting Hygiene:**
   - Save CSVs as UTF-8 without BOM (or read with `encoding="utf-8-sig"`) and avoid outer line-wrapping quotes.
3. **Scoping Review vs. Meta-Analysis Separation (`#7`):**
   - Keep scoping-review evidence mapping distinct from quantitative meta-analysis eligibility.
   - Note registry scope: scoping reviews belong on **OSF** (PROSPERO generally excludes scoping reviews).
   - Separate Risk-of-Bias appraisal (QUADAS-2 for human, SYRCLE for animal) from overall evidence certainty.
4. **Oncology Confounder Filtering:**
   - Apply `protocol/specificity_confounder_framework.md`: exclude pure oncology cohorts lacking an inflammatory arm (`Pure_Oncology_No_Inflammation_Arm`) and flag malignancy/anti-EGFR confounders in clinical cohorts.
5. **Human-in-the-Loop Gate (`#9`):**
   - AI-assisted screening or extraction must never autonomously include/exclude studies or alter extracted values without explicit human approval and source locators.
