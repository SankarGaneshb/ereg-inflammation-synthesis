---
name: independent-reviewer
description: >-
  Read-only, context-isolated Independent Reviewer Gate for ereg-inflammation-synthesis
  (Epiregulin systematic scoping review, donor-aware scRNA-seq/spatial analysis, and
  random-effects meta-analysis). Enforces Dual-Tier Review Routing (INTERNAL REVIEW vs.
  EXTERNAL REVIEW [Sanitized]), P0/P1/P2 adversarial statistical and software audit checks
  (Issues #1-#9), provenance/claim-accuracy checks, and strict 3rd-party secret/PII redaction.
---

# Independent Reviewer Gate (`ereg-inflammation-synthesis`)

This skill defines the **Dual-Tier Review Protocol** for `ereg-inflammation-synthesis`, adapted from `Research_Rover`'s independent reviewer gate for systematic evidence synthesis, single-cell/spatial transcriptomics, and meta-analysis. Always execute **Tier 1 (Internal Independent Review)** via a **read-only, context-isolated subagent** (`EnableWriteTools=false`, e.g., `research`) before committing milestone changes or preparing any external review summary.

---

## 1. Dual-Tier Routing Policy

### Tier 1 — INTERNAL REVIEW (Default, Fast Inner Loop)
Handled completely by the internal read-only Reviewer Subagent + automated `pytest` / `Rscript` / CLI checks:
- **Donor-Aware Single-Cell Inference (`#2`):** Verify no primary disease-vs-control inferential p-values treat individual cells as independent biological replicates; confirm pseudobulk aggregation uses raw counts (or documented appropriate input) grouped by `donor_id × condition × cell_type`, paired vs. unpaired designs are handled explicitly, and multiple-testing correction (`benjamini_hochberg`) is monotonic (`q >= p`, applied to sorted p-values).
- **Structured Extraction & Fail-Closed Parsing (`#3`):** Verify quantitative synthesis (`02_analyze_ereg_synthesis.py`) reads typed per-arm fields (`Arm*_Estimate`, `Arm*_Dispersion`, `Unit`, `Source_Locator`) rather than averaging numbers scraped from free-text prose; confirm mixed units, ranges, and malformed/ambiguous records are quarantined rather than silently averaged.
- **Meta-Analysis Estimand & Small-Study Integrity (`#4`):** Verify each pooled synthesis declares its estimand (`log2_fc`, `log_ratio_of_means`, etc.), checks unit/assay compatibility before pooling, uses matching effect sizes/SEs across forest, LOO, and subgroup `Q_between` scripts (`06`–`08`, `10`), and explicitly flags small-`k` (`k < 5` / `k < 10`) limitations on `I²`, `tau²`, and publication bias.
- **R Pathway Controls & Provenance (`#5`, `#6`):** Verify `01_cellchat_ereg_spatial.R` and `02_nichenet_ereg_targets.R` validate inputs/species/gene IDs/spatial units, never force `"EREG"` into eligible ligands when sender/receptor expression criteria fail, use donor-aware DE rather than cell-level pseudoreplication, record DB/model versions & checksums, and label outputs as **inferred communication hypotheses** (not experimental proof).
- **Protocol, Reproducibility & Gated AI (`#7`, `#8`, `#9`):** Verify `README.md`, `protocol/`, and CI manifests record commit SHA, seeds, package versions, and input checksums; verify no AI features (`#9`) autonomously include/exclude studies, alter extracted values, or present un-cited claims as validated evidence.

### Tier 2 — EXTERNAL REVIEW [Sanitized] (Milestone Gate Only)
Reserved **only** for milestone boundaries or changes requiring external biostatistics, rheumatology/dermatology, or spatial-omics domain authority (never per-commit round trips):
1. **Biostatistical & Meta-Analysis Methodology:** Choice of count-based pseudobulk model (`pydeseq2`/`edgeR`/`limma-voom`), REML + Hartung–Knapp vs. DerSimonian–Laird for small `k`, and `EREG/AREG` ratio estimand validity.
2. **Protocol & Eligibility Governance (`#7`):** Changes to PRISMA-ScR inclusion/exclusion criteria, OSF vs. PROSPERO registry scope, QUADAS-2/SYRCLE appraisal mapping, or oncology-confounder rules.
3. **Breaking Public Schemas & Milestone Acceptance (`#1`–`#9`):** Breaking changes to `ereg_extraction_template.csv`, `prisma_scr_screening_log.csv`, CLI/output CSV schemas, or Issues `#1`–`#9` acceptance criteria.

---

## 2. Mandatory 3rd-Party Secret & Sensitivity Redaction Gate

> [!CAUTION]
> **NEVER reveal secure, proprietary, or sensitive information to any 3rd party.**
> Before preparing ANY summary, PR note, or question for external review, audit the content and BLOCK if any of the following appear:
> - **Secrets, Keys & Tokens:** `.env` files, `GOOGLE_API_KEY`, `GEMINI_API_KEY`, `GITHUB_TOKEN`, bearer tokens, API/cloud credentials, or private keys.
> - **Restricted Data & PII:** Patient-level restricted/unpublished clinical data, embargoed cohort files, or PII/emails/usernames.
> - **Local Host Details:** Absolute local filesystem paths (e.g., `C:\Users\...`, `/home/...`), internal hostnames, or machine-specific `.venv` paths.
> - **Unpatched Vulnerability Exploits:** Route security vulnerabilities privately (e.g., GitHub Private Security Advisory) rather than public issues or third-party chats.
>
> **Allowed Externally:** Public commit SHAs / GitHub PR diffs, sanitized synthetic `.h5ad` or CSV test fixtures, public GEO accessions (`GSE*`), public GitHub Actions run links, and redacted protocol/schema docs.

---

## 3. Read-Only Subagent Audit Checklist

When invoked as the Internal Independent Reviewer (`ereg-independent-reviewer`):
1. **Inspect Actual Evidence Only:** Read `git status`, `git diff`, modified files, and observed `pytest` / `Rscript` / CLI outputs. Do NOT rely on the implementer's claims or explanations.
2. **Adversarial Bypass Hunt:** Attempt to construct invalid or misleading states via CLI/scripts:
   - Synthetic `.h5ad` where one donor has 10× more cells (verify donor `n` and `SE` do not inflate);
   - Incomplete paired donors or `min_donors` violation (verify fail-closed/explicit skip, never silent unpaired pooling of paired samples);
   - Extraction CSV with mixed units (`pg/mL` vs `ng/mL`), ranges (`82-240`), or missing `Source_Locator` (verify quarantine/error, never averaged);
   - Unsorted p-values passed to `benjamini_hochberg` (verify `q >= p` and monotonicity);
   - Absent `EREG` or absent `EGFR` in R fixtures (verify `01_cellchat_ereg_spatial.R` / `02_nichenet_ereg_targets.R` do not force `"EREG"` into results).
3. **Claim-to-Evidence & Provenance Audit:** Verify no unsupported causal, clinical, or validated-biomarker claims exist in `README.md`, `protocol/`, or generated reports, and that `run_manifest.json` (once implemented) matches the run inputs.
4. **Report Format:**
   - **Review Tier:** `INTERNAL REVIEW` (and whether `EXTERNAL REVIEW [Sanitized]` is recommended at milestone boundary: `INTERNAL_ONLY` | `EXTERNAL_ELIGIBLE_REDACTED`)
   - **Findings:** Classified as `P0` (Critical/Statistical-Validity/Data-Integrity), `P1` (Major/Contract/Reproducibility), or `P2` (Minor/Docs/Tests), each with exact `file:line`, observed evidence, and expected fix.
   - **Redaction Check:** `PASS (zero secrets/restricted data/PII/local paths)` or `BLOCKED (reason)`.
   - **Verdict:** `APPROVE` or `REQUEST_CHANGES`.
