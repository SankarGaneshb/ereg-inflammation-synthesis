from __future__ import annotations

import argparse
from pathlib import Path

import matplotlib.pyplot as plt
from matplotlib.patches import FancyBboxPatch
import pandas as pd


REQUIRED_COLS: list[str] = [
    "Record_ID",
    "Source_Database",
    "Accession_or_DOI",
    "First_Author_Year",
    "Title",
    "Record_Type",
    "Duplicate_Status",
    "Title_Abstract_Decision",
    "Full_Text_Retrieved",
    "Full_Text_Decision",
    "Primary_Exclusion_Reason",
    "Secondary_Exclusion_Reason",
    "Included_Qualitative_Synthesis",
    "Included_Quantitative_Meta",
    "Reviewer_Initials",
    "Notes",
]

ALLOWED_STATUS: dict[str, set[str]] = {
    "Duplicate_Status": {"Unique", "Duplicate_Removed"},
    "Title_Abstract_Decision": {"Include", "Exclude", "Not_Screened"},
    "Full_Text_Retrieved": {"Yes", "No_Unretrievable", "NA"},
    "Full_Text_Decision": {"Include", "Exclude", "Not_Screened"},
    "Included_Qualitative_Synthesis": {"Yes", "No"},
    "Included_Quantitative_Meta": {"Yes", "No"},
}


def validate_screening_log(df: pd.DataFrame) -> tuple[pd.DataFrame, list[str]]:
    missing = [c for c in REQUIRED_COLS if c not in df.columns]
    if missing:
        raise ValueError(f"Missing required screening columns: {missing}")

    clean = df.copy()
    for col in REQUIRED_COLS:
        clean[col] = clean[col].fillna("NA").astype(str).str.strip().replace({"": "NA", "nan": "NA"})

    warnings: list[str] = []
    if clean["Record_ID"].duplicated().any():
        dups = clean.loc[clean["Record_ID"].duplicated(), "Record_ID"].tolist()
        warnings.append(f"Duplicate Record_IDs found: {dups}")

    for col, allowed in ALLOWED_STATUS.items():
        bad = clean.loc[~clean[col].isin(allowed), ["Record_ID", col]]
        if not bad.empty:
            warnings.append(f"Invalid values in '{col}': {bad.to_dict('records')}")

    # Logical consistency checks across PRISMA stages
    dup_screened = clean[
        (clean["Duplicate_Status"] == "Duplicate_Removed") & (clean["Title_Abstract_Decision"] != "Not_Screened")
    ]
    if not dup_screened.empty:
        warnings.append(f"Duplicates marked as screened: {dup_screened['Record_ID'].tolist()}")

    ft_no_reason = clean[
        (clean["Full_Text_Decision"] == "Exclude") & (clean["Primary_Exclusion_Reason"].isin({"NA", "Duplicate_Record"}))
    ]
    if not ft_no_reason.empty:
        warnings.append(f"Full-text exclusions missing specific Primary_Exclusion_Reason: {ft_no_reason['Record_ID'].tolist()}")

    inc_mismatch = clean[
        (clean["Full_Text_Decision"] == "Include") & (clean["Included_Qualitative_Synthesis"] != "Yes")
    ]
    if not inc_mismatch.empty:
        warnings.append(f"Included full-text records not marked Yes in Included_Qualitative_Synthesis: {inc_mismatch['Record_ID'].tolist()}")

    return clean, warnings


def compute_prisma_counts(df: pd.DataFrame) -> tuple[dict[str, int], pd.DataFrame, pd.DataFrame]:
    db_sources = {"PubMed", "Embase", "Web_of_Science", "Scopus"}
    reg_sources = {"GEO", "ArrayExpress", "CELLxGENE", "Patent_Forward_Citation", "Preprint_bioRxiv_medRxiv", "Other"}

    n_identified_db = int(df["Source_Database"].isin(db_sources).sum())
    n_identified_reg = int(df["Source_Database"].isin(reg_sources).sum())
    n_identified_total = len(df)

    n_duplicates = int((df["Duplicate_Status"] == "Duplicate_Removed").sum())
    unique_df = df[df["Duplicate_Status"] == "Unique"]
    n_screened_ta = int((unique_df["Title_Abstract_Decision"].isin({"Include", "Exclude"})).sum())
    n_excluded_ta = int((unique_df["Title_Abstract_Decision"] == "Exclude").sum())

    sought_df = unique_df[unique_df["Title_Abstract_Decision"] == "Include"]
    n_sought_ft = len(sought_df)
    n_not_retrieved = int((sought_df["Full_Text_Retrieved"] == "No_Unretrievable").sum())

    assessed_df = sought_df[sought_df["Full_Text_Retrieved"] == "Yes"]
    n_assessed_ft = len(assessed_df)
    ft_excluded_df = assessed_df[assessed_df["Full_Text_Decision"] == "Exclude"]
    n_excluded_ft = len(ft_excluded_df)

    included_df = assessed_df[assessed_df["Full_Text_Decision"] == "Include"]
    n_included_qual = int((included_df["Included_Qualitative_Synthesis"] == "Yes").sum())
    n_included_quant = int((included_df["Included_Quantitative_Meta"] == "Yes").sum())

    counts = {
        "identified_databases": n_identified_db,
        "identified_registries_geo_patents": n_identified_reg,
        "identified_total": n_identified_total,
        "duplicates_removed": n_duplicates,
        "records_screened_title_abstract": n_screened_ta,
        "records_excluded_title_abstract": n_excluded_ta,
        "reports_sought_retrieval": n_sought_ft,
        "reports_not_retrieved": n_not_retrieved,
        "reports_assessed_eligibility": n_assessed_ft,
        "reports_excluded_full_text": n_excluded_ft,
        "studies_included_qualitative_scoping": n_included_qual,
        "studies_included_quantitative_meta": n_included_quant,
    }

    stage_table = pd.DataFrame(
        [{"PRISMA_Stage": k, "Count": v} for k, v in counts.items()]
    )

    # Breakdown of full-text exclusion reasons + source counts
    ft_reasons = (
        ft_excluded_df["Primary_Exclusion_Reason"]
        .value_counts()
        .rename_axis("Exclusion_Reason")
        .reset_index(name="Full_Text_Excluded_Count")
    )
    ta_reasons = (
        unique_df[unique_df["Title_Abstract_Decision"] == "Exclude"]["Primary_Exclusion_Reason"]
        .value_counts()
        .rename_axis("Exclusion_Reason")
        .reset_index(name="Title_Abstract_Excluded_Count")
    )
    reasons_table = pd.merge(ft_reasons, ta_reasons, on="Exclusion_Reason", how="outer").fillna(0)
    reasons_table["Full_Text_Excluded_Count"] = reasons_table["Full_Text_Excluded_Count"].astype(int)
    reasons_table["Title_Abstract_Excluded_Count"] = reasons_table["Title_Abstract_Excluded_Count"].astype(int)

    return counts, stage_table, reasons_table


def _draw_box(ax: plt.Axes, x: float, y: float, w: float, h: float, text: str, facecolor: str = "#FFFFFF", edgecolor: str = "#1565C0", fontsize: float = 8.5) -> None:
    box = FancyBboxPatch(
        (x, y),
        w,
        h,
        boxstyle="round,pad=0.015,rounding_size=0.02",
        facecolor=facecolor,
        edgecolor=edgecolor,
        linewidth=1.3,
    )
    ax.add_patch(box)
    ax.text(x + w / 2.0, y + h / 2.0, text, ha="center", va="center", fontsize=fontsize, color="#111111")


def _draw_arrow(ax: plt.Axes, x1: float, y1: float, x2: float, y2: float) -> None:
    ax.annotate("", xy=(x2, y2), xytext=(x1, y1), arrowprops=dict(arrowstyle="->", color="#37474F", lw=1.3))


def render_prisma_diagram(counts: dict[str, int], reasons_df: pd.DataFrame, out_path: Path) -> None:
    fig, ax = plt.subplots(figsize=(11.5, 8.5))
    ax.set_xlim(0, 1)
    ax.set_ylim(0, 1)
    ax.axis("off")

    ax.text(0.5, 0.965, "PRISMA-ScR Flow Diagram: Epiregulin (EREG) Systematic Scoping Review", ha="center", va="center", fontsize=12, fontweight="bold", color="#0D47A1")

    # Stage banners on left
    _draw_box(ax, 0.02, 0.77, 0.13, 0.14, "Identification", facecolor="#E3F2FD", edgecolor="#1565C0", fontsize=9)
    _draw_box(ax, 0.02, 0.30, 0.13, 0.42, "Screening &\nEligibility", facecolor="#E8F5E9", edgecolor="#2E7D32", fontsize=9)
    _draw_box(ax, 0.02, 0.06, 0.13, 0.18, "Included", facecolor="#FFF3E0", edgecolor="#EF6C00", fontsize=9)

    # Identification boxes
    id_text = (
        f"Records identified (n = {counts['identified_total']})\n"
        f"• Databases (PubMed, Embase, WoS, Scopus): n = {counts['identified_databases']}\n"
        f"• Registries / GEO / CELLxGENE / Patents: n = {counts['identified_registries_geo_patents']}"
    )
    _draw_box(ax, 0.18, 0.77, 0.40, 0.14, id_text, facecolor="#FFFFFF", edgecolor="#1565C0")

    dup_text = f"Duplicate records removed\nbefore screening\n(n = {counts['duplicates_removed']})"
    _draw_box(ax, 0.64, 0.77, 0.33, 0.14, dup_text, facecolor="#FAFAFA", edgecolor="#78909C")
    _draw_arrow(ax, 0.58, 0.84, 0.64, 0.84)

    # Screening (Title/Abstract)
    _draw_arrow(ax, 0.38, 0.77, 0.38, 0.71)
    scr_text = f"Records screened\n(Title & Abstract)\n(n = {counts['records_screened_title_abstract']})"
    _draw_box(ax, 0.18, 0.60, 0.40, 0.11, scr_text, facecolor="#FFFFFF", edgecolor="#2E7D32")

    ex_ta_text = f"Records excluded at\nTitle & Abstract\n(n = {counts['records_excluded_title_abstract']})"
    _draw_box(ax, 0.64, 0.60, 0.33, 0.11, ex_ta_text, facecolor="#FFEBEE", edgecolor="#C62828")
    _draw_arrow(ax, 0.58, 0.655, 0.64, 0.655)

    # Retrieval
    _draw_arrow(ax, 0.38, 0.60, 0.38, 0.55)
    sought_text = f"Reports sought for retrieval\n(n = {counts['reports_sought_retrieval']})"
    _draw_box(ax, 0.18, 0.46, 0.40, 0.09, sought_text, facecolor="#FFFFFF", edgecolor="#2E7D32")

    not_ret_text = f"Reports not retrieved\n(n = {counts['reports_not_retrieved']})"
    _draw_box(ax, 0.64, 0.46, 0.33, 0.09, not_ret_text, facecolor="#FFEBEE", edgecolor="#C62828")
    _draw_arrow(ax, 0.58, 0.505, 0.64, 0.505)

    # Full-text eligibility
    _draw_arrow(ax, 0.38, 0.46, 0.38, 0.41)
    elig_text = f"Reports assessed for\nfull-text eligibility\n(n = {counts['reports_assessed_eligibility']})"
    _draw_box(ax, 0.18, 0.29, 0.40, 0.12, elig_text, facecolor="#FFFFFF", edgecolor="#2E7D32")

    ft_lines = [f"Reports excluded at full text (n = {counts['reports_excluded_full_text']})"]
    for _, r in reasons_df[reasons_df["Full_Text_Excluded_Count"] > 0].iterrows():
        ft_lines.append(f"• {r['Exclusion_Reason']}: n = {int(r['Full_Text_Excluded_Count'])}")
    _draw_box(ax, 0.64, 0.27, 0.33, 0.15, "\n".join(ft_lines), facecolor="#FFEBEE", edgecolor="#C62828", fontsize=7.8)
    _draw_arrow(ax, 0.58, 0.35, 0.64, 0.35)

    # Included
    _draw_arrow(ax, 0.38, 0.29, 0.38, 0.23)
    inc_text = (
        f"Studies / cohorts included in scoping review (n = {counts['studies_included_qualitative_scoping']})\n"
        f"• Included in quantitative / meta-analytic synthesis: n = {counts['studies_included_quantitative_meta']}"
    )
    _draw_box(ax, 0.18, 0.06, 0.62, 0.17, inc_text, facecolor="#FFF8E1", edgecolor="#EF6C00", fontsize=9)

    plt.tight_layout()
    out_path.parent.mkdir(parents=True, exist_ok=True)
    plt.savefig(out_path, dpi=300, bbox_inches="tight")
    plt.close(fig)


def main() -> None:
    parser = argparse.ArgumentParser(description="Validate PRISMA-ScR screening log and generate flow diagram.")
    parser.add_argument("--csv", type=Path, default=Path("data/templates/prisma_scr_screening_log.csv"))
    parser.add_argument("--out-dir", type=Path, default=Path("outputs/tables"))
    args = parser.parse_args()

    raw_df = pd.read_csv(args.csv, dtype=str)
    clean_df, warnings = validate_screening_log(raw_df)
    counts, stage_df, reasons_df = compute_prisma_counts(clean_df)

    args.out_dir.mkdir(parents=True, exist_ok=True)
    clean_df.to_csv(args.out_dir / "validated_prisma_screening_log.csv", index=False)
    stage_df.to_csv(args.out_dir / "prisma_scr_stage_counts.csv", index=False)
    reasons_df.to_csv(args.out_dir / "prisma_scr_exclusion_reasons.csv", index=False)

    if warnings:
        (args.out_dir / "prisma_screening_warnings.txt").write_text("\n".join(warnings), encoding="utf-8")
        print(f"[WARN] {len(warnings)} screening log warning(s) written to prisma_screening_warnings.txt")

    fig_path = args.out_dir / "prisma_scr_flow_diagram.png"
    render_prisma_diagram(counts, reasons_df, fig_path)

    print("=== PRISMA-ScR Stage Counts ===")
    print(stage_df.to_string(index=False))
    print(f"\nSaved PRISMA-ScR diagram to: {fig_path}")


if __name__ == "__main__":
    main()