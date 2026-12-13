# Search Strategies & Execution Record (2006–2026)

- **Date Window:** `2006-01-01` to `2026-12-31` (anchored to patent `AU2007323115A1` / `WO2008062359` priority date `2006-11-20`)
- **Language Limits:** English (or non-English with English abstract for title/abstract screening)
- **Export Formats:** PubMed/MEDLINE NBIB/CSV, GEO SOFT/esummary CSV (`03_geo_scanpy_ereg_pipeline.py`), RIS/CSV for external bibliographic databases.

## 1. PubMed / MEDLINE (NCBI E-utilities / Web)
```text
("epiregulin"[Title/Abstract] OR "EREG"[Title/Abstract] OR "epiregulin"[Supplementary Concept])
AND
(
  "Arthritis, Rheumatoid"[Mesh] OR "rheumatoid arthritis"[Title/Abstract] OR "synoviocytes"[Title/Abstract] OR "synovial fibroblast*"[Title/Abstract]
  OR
  "Psoriasis"[Mesh] OR "psoriasis"[Title/Abstract] OR "psoriatic"[Title/Abstract] OR "keratinocyte*"[Title/Abstract]
  OR
  ("Biomarkers"[Mesh] OR "biomarker*"[Title/Abstract] OR "drug response"[Title/Abstract] OR "treatment response"[Title/Abstract] OR "inflammation amplifier"[Title/Abstract])
)
AND ("2006/01/01"[Date - Publication] : "2026/12/31"[Date - Publication])
```

## 2. NCBI GEO Single-Cell & Spatial (RA Synovium)
Executed via `03_geo_scanpy_ereg_pipeline.py --search-geo` (`db=gds`, `retmax=30`, `esummary` + `GEOparse`):
```text
("rheumatoid arthritis"[All Fields] OR "synovium"[All Fields] OR "synovial"[All Fields] OR "fibroblast-like synoviocytes"[All Fields])
AND ("single cell"[All Fields] OR "scRNA-seq"[All Fields] OR "snRNA-seq"[All Fields] OR "spatial transcriptomics"[All Fields] OR "Visium"[All Fields])
AND "Homo sapiens"[Organism] AND "gse"[Entry Type]
```

## 3. NCBI GEO Single-Cell & Spatial (Psoriatic Skin)
```text
("psoriasis"[All Fields] OR "psoriatic"[All Fields] OR "lesional skin"[All Fields])
AND ("single cell"[All Fields] OR "scRNA-seq"[All Fields] OR "snRNA-seq"[All Fields] OR "spatial transcriptomics"[All Fields] OR "Visium"[All Fields])
AND "Homo sapiens"[Organism] AND "gse"[Entry Type]
```

## 4. Execution Log
| Source | Platform | Last Executed | Cut-Off | Status |
| :--- | :--- | :--- | :--- | :--- |
| NCBI GEO (`RA` & `PsO` scRNA/spatial) | `03_geo_scanpy_ereg_pipeline.py` | 2026-12-13 | 2026-12-31 | Executed (`30` GSE candidates logged in `geo_sc_candidates.csv`) |
| PubMed / MEDLINE | NCBI PubMed | Pending full export | 2026-12-31 | Strategy frozen; awaiting full screening export into `prisma_scr_screening_log.csv` |
| Embase / Web of Science / Scopus | Institutional / Web | Optional supplementary | 2026-12-31 | Use equivalent title/abstract Boolean terms above; log hits in `prisma_scr_screening_log.csv` |
