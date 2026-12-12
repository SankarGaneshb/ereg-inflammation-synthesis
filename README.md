# Epiregulin (`EREG`) in Rheumatoid Arthritis, Psoriasis, and Inflammatory Biomarker Research

A reproducible systematic scoping review, single-cell/spatial transcriptomics, and random-effects meta-analysis repository evaluating **epiregulin (`EREG`)** across **rheumatoid arthritis (RA)**, **psoriasis (PsO/PsA)**, and **inflammatory biomarker research** (2006–2026).

## Structure
- `protocol/`: OSF/PROSPERO registration summary, database search strings, QUADAS-2 & SYRCLE rubrics, and oncology confounder framework.
- `data/templates/ereg_extraction_template.csv`: 23-column standardized extraction schema.
- `scripts/python/`: Validation, traffic-light RoB plotting, GEOparse/scanpy extraction, donor pseudo-bulk, DerSimonian-Laird random-effects meta-analysis, LOO sensitivity, and RE vs. FE subgroup heterogeneity (`Q_between`) scripts.
- `scripts/r/`: CellChat and NicheNet `EREG -> EGFR/ErbB` ligand-receptor workflows.
