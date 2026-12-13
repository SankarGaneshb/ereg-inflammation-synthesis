from __future__ import annotations

import argparse
from pathlib import Path
import sys

import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parent))
from ereg_common import write_run_manifest  # noqa: E402


PROMPT_TEMPLATE_VERSION = "ereg-ai-brief-v1.0"


def detect_contradictions(df: pd.DataFrame) -> pd.DataFrame:
    """Surface conflicting EREG directions or mechanistic claims within Disease_Model / Biospecimen strata."""
    required = {"Study_ID", "Disease_Model", "Biospecimen_Type", "Assay_Platform", "EREG_Direction", "Mechanistic_Role_Claimed"}
    missing = sorted(required - set(df.columns))
    if missing:
        raise ValueError(f"Missing columns for contradiction detection: {missing}")

    rows = []
    for (dm, bio), grp in df.groupby(["Disease_Model", "Biospecimen_Type"], sort=False):
        dirs = sorted({str(x).strip() for x in grp["EREG_Direction"] if str(x).strip() not in {"", "NR", "NA"}})
        roles = sorted({str(x).strip() for x in grp["Mechanistic_Role_Claimed"] if str(x).strip() not in {"", "NR", "NA", "Not_Assessed"}})
        if len(dirs) > 1 or len(roles) > 1:
            rows.append({
                "Disease_Model": str(dm),
                "Biospecimen_Type": str(bio),
                "n_studies": int(len(grp)),
                "study_ids": "; ".join(grp["Study_ID"].astype(str).tolist()),
                "observed_directions": " vs ".join(dirs) if dirs else "NR",
                "observed_mechanistic_roles": " vs ".join(roles) if roles else "Not_Assessed",
                "contradiction_flag": "CONFLICTING_EVIDENCE_REQUIRES_REVIEW",
            })
    return pd.DataFrame(rows)


def stage_human_gated_extractions(df: pd.DataFrame) -> pd.DataFrame:
    """Emit AI-assisted candidate rows with mandatory citation/locator provenance and human_approved=False."""
    staged = df.copy()
    staged["has_source_locator"] = staged["Source_Locator"].astype(str).str.strip().apply(
        lambda x: x.upper() not in {"", "NR", "NA", "NONE", "NAN"}
    )
    staged["has_verbatim_quote"] = staged["Source_Quantitative_Quote"].astype(str).str.strip().apply(
        lambda x: x.upper() not in {"", "NR", "NA", "NONE", "NAN"}
    )
    staged["provenance_complete"] = staged["has_source_locator"] & staged["has_verbatim_quote"]
    staged["human_approved"] = False
    staged["ai_review_status"] = staged["provenance_complete"].map(
        lambda ok: "PENDING_HUMAN_APPROVAL" if ok else "BLOCKED_MISSING_CITATION_OR_QUOTE"
    )
    return staged


def build_research_brief(
    df: pd.DataFrame,
    contradictions: pd.DataFrame,
    question: str,
    provider: str,
    model_version: str,
) -> str:
    """Generate a provenance-tagged Markdown brief separating observations, statistics, predictions, and hypotheses."""
    lines = [
        "# Provenance-First AI Research Brief (Human Review Required)",
        "",
        f"- **Bounded Research Question:** {question}",
        f"- **Provider / Model:** `{provider}` / `{model_version}`",
        f"- **Prompt Template Version:** `{PROMPT_TEMPLATE_VERSION}`",
        "- **Governance Notice:** AI outputs are assistive only and cannot autonomously include/exclude studies or alter extracted values.",
        "",
        "## 1. Direct Observations (Citation-Linked)",
    ]
    for _, r in df.iterrows():
        loc = r.get("Source_Locator", "NR")
        quote = r.get("Source_Quantitative_Quote", "NR")
        lines.append(
            f"- **{r['Study_ID']}** (`{r['Disease_Model']}`, `{r['Biospecimen_Type']}`, `{r['Assay_Platform']}`): "
            f"`{r['EREG_Direction']}` | Quote: \"{quote}\" (Locator: `{loc}`)"
        )

    lines.extend([
        "",
        "## 2. Contradictions & Heterogeneity Surfaced (Not Collapsed)",
    ])
    if contradictions.empty:
        lines.append("- No directional or mechanistic contradictions detected within the verified corpus.")
    else:
        for _, c in contradictions.iterrows():
            lines.append(
                f"- **{c['Disease_Model']} / {c['Biospecimen_Type']}** ({c['study_ids']}): "
                f"Directions=`{c['observed_directions']}`, Roles=`{c['observed_mechanistic_roles']}`"
            )

    lines.extend([
        "",
        "## 3. Computational Predictions (Not Experimental Proof)",
        "- Single-cell pseudobulk NB GLM (`05`), REML-HKSJ pooling (`06`–`08`), and CellChat/NicheNet (`scripts/r/`) outputs represent computational inferences/hypotheses requiring experimental validation.",
        "",
        "## 4. Open Hypotheses for Researcher Review",
        "- Evaluate whether `EREG/AREG` ratio divergence between stromal/myeloid niches and keratinocytes holds across larger donor-replicated cohorts.",
    ])
    return "\n".join(lines) + "\n"


def main() -> None:
    parser = argparse.ArgumentParser(
        description="Provenance-first AI research intelligence prototype (disabled unless --enable-ai-assist is set)."
    )
    parser.add_argument("--csv", type=Path, required=True)
    parser.add_argument("--question", type=str, default="Is EREG specifically elevated in RA/PsA/PsO inflammatory niches?")
    parser.add_argument("--enable-ai-assist", action="store_true", help="Explicit opt-in flag; disabled by default.")
    parser.add_argument("--provider", choices=["offline_rule", "mock"], default="offline_rule")
    parser.add_argument("--model-version", type=str, default="deterministic-provenance-v1")
    parser.add_argument("--authorize-external", action="store_true", help="Required before any external model upload.")
    parser.add_argument("--out-dir", type=Path, default=Path("outputs/tables/ai_assist"))
    args = parser.parse_args()

    if not args.enable_ai_assist:
        print("AI assist is disabled by default (pass --enable-ai-assist to run). Deterministic pipeline unaffected.")
        return

    args.out_dir.mkdir(parents=True, exist_ok=True)
    df = pd.read_csv(args.csv, encoding="utf-8-sig")
    staged = stage_human_gated_extractions(df)
    contradictions = detect_contradictions(df)
    brief = build_research_brief(
        df=df,
        contradictions=contradictions,
        question=args.question,
        provider=args.provider,
        model_version=args.model_version,
    )

    staged.to_csv(args.out_dir / "ai_proposed_extractions.csv", index=False)
    contradictions.to_csv(args.out_dir / "ai_contradictions.csv", index=False)
    (args.out_dir / "ai_research_brief.md").write_text(brief, encoding="utf-8")

    write_run_manifest(
        args.out_dir,
        script_name=Path(__file__).name,
        params={**vars(args), "prompt_template_version": PROMPT_TEMPLATE_VERSION},
        input_paths=[args.csv],
    )
    print(f"Generated human-gated AI brief and staged {len(staged)} record(s) in {args.out_dir}")


if __name__ == "__main__":
    main()
