from __future__ import annotations

import argparse
from pathlib import Path
import sys
import matplotlib.pyplot as plt
from matplotlib.patches import Circle, Patch
import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parent))
from ereg_common import write_run_manifest  # noqa: E402

REQUIRED_COLUMNS: list[str] = [
    "Study_ID", "DOI_or_Patent_ID", "Study_Design", "Disease_Model",
    "Cohort_Sample_Size", "Treatment_Exposure", "Biospecimen_Type",
    "EREG_Isoform_Target", "Assay_Platform", "Assay_Vendor_Kit",
    "EREG_Direction", "Arm1_Group", "Arm1_N", "Arm1_Stat_Type",
    "Arm1_Estimate", "Arm1_Dispersion", "Arm2_Group", "Arm2_N",
    "Arm2_Stat_Type", "Arm2_Estimate", "Arm2_Dispersion", "Unit",
    "Source_Locator", "Source_Quantitative_Quote", "Statistical_Significance",
    "Activity_Correlation", "Diagnostic_Accuracy", "Drug_Response_Outcome",
    "Mechanistic_Role_Claimed", "Key_Pathway_Nodes", "RoB_Tool_Used",
    "RoB_Patient_Selection", "RoB_Assay_Conduct", "Confounders_Addressed",
    "Overall_Evidence_Grade",
]

ALLOWED_VALUES: dict[str, set[str]] = {
    "Study_Design": {"Human_CrossSectional", "Human_Cohort_Prospective", "Human_RCT", "InVivo_Animal", "InVitro_Cell", "MultiOmics_Reanalysis", "NR"},
    "Disease_Model": {"RA", "PsO", "PsA", "CIA_Arthritis_Model", "IMQ_Psoriasis_Model", "Other_Inflammatory", "Oncology_Comparator", "NR"},
    "EREG_Direction": {"Upregulated", "Downregulated", "Unchanged", "Biphasic", "NR", "NA"},
    "Arm1_Stat_Type": {"Mean_SD", "Mean_SE", "Median_IQR", "Log2FC", "NR", "NA"},
    "Arm2_Stat_Type": {"Mean_SD", "Mean_SE", "Median_IQR", "Log2FC", "NR", "NA"},
    "Unit": {"pg/mL", "ng/mL", "Log2FC", "Fold_Change", "Relative_Units", "NR", "NA"},
    "Mechanistic_Role_Claimed": {"Pro_Inflammatory_Amplifier", "Pro_Hyperproliferative", "Protective_Barrier_Repair", "Dual_Context_Dependent", "Not_Assessed", "NR"},
    "RoB_Tool_Used": {"QUADAS-2", "ROBINS-I", "SYRCLE", "InVitro_Checklist", "NR", "NA"},
    "RoB_Patient_Selection": {"Low", "High", "Unclear", "NR", "NA", "Not_Applicable"},
    "RoB_Assay_Conduct": {"Low", "High", "Unclear", "NR", "NA", "Not_Applicable"},
    "Overall_Evidence_Grade": {"High", "Moderate", "Low", "Very_Low", "NR"},
}

ROB_COLOR_MAP: dict[str, tuple[str, str]] = {
    "Low": ("#2E7D32", "Low"),
    "Unclear": ("#F9A825", "Unclear"),
    "High": ("#C62828", "High"),
    "NR": ("#90A4AE", "NR"),
    "NA": ("#CFD8DC", "NA"),
}

def validate_dataframe(df: pd.DataFrame) -> tuple[pd.DataFrame, list[str]]:
    issues: list[str] = []
    missing_cols = [c for c in REQUIRED_COLUMNS if c not in df.columns]
    if missing_cols:
        raise ValueError(f"Missing required columns: {missing_cols}")

    cleaned = df.copy()
    for col in REQUIRED_COLUMNS:
        cleaned[col] = cleaned[col].fillna("NR").astype(str).str.strip().replace({"": "NR", "nan": "NR", "None": "NR"})

    if cleaned["Study_ID"].duplicated().any():
        dups = cleaned.loc[cleaned["Study_ID"].duplicated(), "Study_ID"].tolist()
        issues.append(f"Duplicate Study_ID values found: {dups}")

    for col, allowed in ALLOWED_VALUES.items():
        invalid_mask = ~cleaned[col].isin(allowed)
        if invalid_mask.any():
            bad_rows = cleaned.loc[invalid_mask, ["Study_ID", col]].to_dict("records")
            issues.append(f"Invalid values in '{col}': {bad_rows}")

    return cleaned, issues

def _plot_traffic_light_panel(ax: plt.Axes, sub_df: pd.DataFrame, title: str, domain_cols: list[tuple[str, str]]) -> None:
    if sub_df.empty:
        ax.set_title(f"{title} (n=0)")
        ax.axis("off")
        return

    n_rows, n_cols = len(sub_df), len(domain_cols)
    ax.set_xlim(-0.6, n_cols - 0.4)
    ax.set_ylim(-0.6, n_rows - 0.4)
    ax.invert_yaxis()

    for r_idx, (_, row) in enumerate(sub_df.iterrows()):
        for c_idx, (col_name, _) in enumerate(domain_cols):
            val = row.get(col_name, "NR")
            color, short_lbl = ROB_COLOR_MAP.get(val, ("#90A4AE", val[:3]))
            ax.add_patch(Circle((c_idx, r_idx), radius=0.33, facecolor=color, edgecolor="#263238", linewidth=1.0))
            ax.text(c_idx, r_idx, short_lbl[0] if short_lbl in {"Low", "High", "Unclear"} else short_lbl,
                    ha="center", va="center", color="white" if val in {"Low", "High"} else "#111111", fontsize=8.5, fontweight="bold")

    ax.set_xticks(range(n_cols))
    ax.set_xticklabels([label for _, label in domain_cols], rotation=20, ha="right", fontsize=9)
    ax.set_yticks(range(n_rows))
    ax.set_yticklabels(sub_df["Study_ID"].tolist(), fontsize=8.5)
    ax.set_title(f"{title} (n={n_rows})", fontsize=11, fontweight="bold", pad=10)
    ax.set_aspect("equal")
    for spine in ax.spines.values():
        spine.set_visible(False)

def generate_rob_chart(df: pd.DataFrame, output_path: Path) -> None:
    quadas_df = df[df["RoB_Tool_Used"] == "QUADAS-2"].copy()
    syrcle_df = df[df["RoB_Tool_Used"] == "SYRCLE"].copy()
    quadas_domains = [("RoB_Patient_Selection", "Patient Selection"), ("RoB_Assay_Conduct", "Index Test / Assay"), ("Overall_Evidence_Grade", "Evidence Grade")]
    syrcle_domains = [("RoB_Patient_Selection", "Selection / Strain"), ("RoB_Assay_Conduct", "Assay / Performance"), ("Overall_Evidence_Grade", "Evidence Grade")]

    fig, axes = plt.subplots(1, 2, figsize=(12, max(4.5, 0.55 * max(len(quadas_df), len(syrcle_df), 3) + 2)))
    _plot_traffic_light_panel(axes[0], quadas_df, "QUADAS-2 (Human Biomarker)", quadas_domains)
    _plot_traffic_light_panel(axes[1], syrcle_df, "SYRCLE (Animal Models)", syrcle_domains)

    legend_handles = [
        Patch(facecolor="#2E7D32", edgecolor="#263238", label="Low Risk / High Grade"),
        Patch(facecolor="#F9A825", edgecolor="#263238", label="Unclear Risk / Moderate"),
        Patch(facecolor="#C62828", edgecolor="#263238", label="High Risk / Low-Very Low"),
        Patch(facecolor="#90A4AE", edgecolor="#263238", label="NR / Not Reported"),
    ]
    fig.legend(handles=legend_handles, loc="lower center", ncol=4, frameon=True, bbox_to_anchor=(0.5, -0.02))
    plt.tight_layout(rect=[0, 0.05, 1, 1])
    output_path.parent.mkdir(parents=True, exist_ok=True)
    plt.savefig(output_path, dpi=300, bbox_inches="tight")
    plt.close(fig)

def main() -> None:
    parser = argparse.ArgumentParser(description="Validate EREG extraction CSV and plot RoB traffic-light chart.")
    parser.add_argument("--csv", type=Path, required=True)
    parser.add_argument("--out-dir", type=Path, default=Path("outputs/tables"))
    args = parser.parse_args()

    cleaned_df, issues = validate_dataframe(pd.read_csv(args.csv, dtype=str))
    args.out_dir.mkdir(parents=True, exist_ok=True)
    cleaned_df.to_csv(args.out_dir / "validated_extractions.csv", index=False)
    if issues:
        (args.out_dir / "validation_warnings.txt").write_text("\n".join(issues), encoding="utf-8")
    generate_rob_chart(cleaned_df, args.out_dir / "rob_traffic_light.png")
    write_run_manifest(args.out_dir, Path(__file__).name, vars(args), [args.csv])
    print(f"Validated {len(cleaned_df)} rows. Warnings: {len(issues)}")

if __name__ == "__main__":
    main()
