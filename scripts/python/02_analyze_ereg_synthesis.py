from __future__ import annotations

import argparse
from pathlib import Path
import re
import sys

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parent))
from ereg_common import write_run_manifest  # noqa: E402


VALID_STAT_TYPES = {"Mean_SD", "Mean_SE", "Median_IQR", "Log2FC"}
VALID_UNITS = {"pg/mL", "ng/mL", "Log2FC", "Fold_Change", "Relative_Units"}
IQR_RANGE_RE = re.compile(r"^\s*[-+]?\d+(?:\.\d+)?\s*(?:-|–|to)\s*[-+]?\d+(?:\.\d+)?\s*$")


def _parse_float(val: object) -> float | None:
    if val is None or (isinstance(val, float) and np.isnan(val)):
        return None
    s = str(val).strip()
    if s.upper() in {"", "NR", "NA", "NONE", "NAN"}:
        return None
    # Reject ranges, percentages, or multi-number prose
    if not re.fullmatch(r"[-+]?\d+(?:\.\d+)?", s):
        return None
    return float(s)


def _parse_positive_int(val: object) -> int | None:
    f = _parse_float(val)
    if f is None or f <= 0 or abs(f - round(f)) > 1e-6:
        return None
    return int(round(f))


def validate_and_compute_structured_metrics(df: pd.DataFrame) -> tuple[pd.DataFrame, pd.DataFrame]:
    """Validate typed per-arm extraction fields; quarantine ambiguous or incomplete records."""
    required = {
        "Study_ID", "Disease_Model", "Arm1_Group", "Arm1_N", "Arm1_Stat_Type",
        "Arm1_Estimate", "Arm1_Dispersion", "Arm2_Group", "Arm2_N", "Arm2_Stat_Type",
        "Arm2_Estimate", "Arm2_Dispersion", "Unit", "Source_Locator", "Source_Quantitative_Quote",
    }
    missing = sorted(required - set(df.columns))
    if missing:
        raise ValueError(f"Missing structured extraction columns: {missing}")

    valid_rows = []
    quarantined_rows = []

    for _, row in df.iterrows():
        reasons: list[str] = []
        unit = str(row["Unit"]).strip()
        st1 = str(row["Arm1_Stat_Type"]).strip()
        st2 = str(row["Arm2_Stat_Type"]).strip()
        loc = str(row["Source_Locator"]).strip()

        if unit not in VALID_UNITS:
            reasons.append(f"Invalid/unlabeled Unit: '{unit}'")
        if st1 not in VALID_STAT_TYPES or st2 not in VALID_STAT_TYPES:
            reasons.append(f"Invalid Stat_Type: Arm1='{st1}', Arm2='{st2}'")
        elif st1 != st2:
            reasons.append(f"Mismatched Arm Stat_Types: '{st1}' vs '{st2}'")
        if not loc or loc.upper() in {"NR", "NA", "NONE", "NAN"}:
            reasons.append("Missing Source_Locator")

        est1 = _parse_float(row["Arm1_Estimate"])
        est2 = _parse_float(row["Arm2_Estimate"])
        n1 = _parse_positive_int(row["Arm1_N"])
        n2 = _parse_positive_int(row["Arm2_N"])
        if est1 is None or est2 is None:
            reasons.append("Non-numeric or ambiguous Arm Estimate (never scraped from prose)")
        if n1 is None or n2 is None:
            reasons.append("Invalid Arm N")

        disp1 = str(row["Arm1_Dispersion"]).strip()
        disp2 = str(row["Arm2_Dispersion"]).strip()
        if st1 in {"Mean_SD", "Mean_SE", "Log2FC"}:
            if _parse_float(disp1) is None or _parse_float(disp2) is None:
                reasons.append(f"Expected numeric SD/SE dispersion for {st1}")
        elif st1 == "Median_IQR":
            if not (IQR_RANGE_RE.match(disp1) and IQR_RANGE_RE.match(disp2)):
                reasons.append("Expected 'low-high' IQR range for Median_IQR")

        if reasons:
            q_row = row.to_dict()
            q_row["Quarantine_Reason"] = "; ".join(reasons)
            quarantined_rows.append(q_row)
            continue

        rec = row.to_dict()
        rec["Arm1_Estimate_Num"] = est1
        rec["Arm2_Estimate_Num"] = est2
        rec["Arm1_N_Num"] = n1
        rec["Arm2_N_Num"] = n2
        rec["Arm_Difference"] = round(est1 - est2, 4)
        rec["Estimand_Label"] = f"{st1} ({unit})"
        valid_rows.append(rec)

    return pd.DataFrame(valid_rows), pd.DataFrame(quarantined_rows)


def parse_roc_auc(text: str) -> tuple[float, float, float, float]:
    if not isinstance(text, str) or text.strip().upper() in {"", "NR", "NA", "NONE", "NAN", "NOT_APPLICABLE"}:
        return np.nan, np.nan, np.nan, np.nan
    auc_m = re.search(r"(?:ROC-?AUC|AUC)\s*[:=]?\s*(0?\.\d+|1\.0+)", text, flags=re.IGNORECASE)
    if not auc_m:
        return np.nan, np.nan, np.nan, np.nan
    auc_v = float(auc_m.group(1))
    ci_m = re.search(r"(?:95%\s*)?CI\s*[:=]?\s*(0?\.\d+|1\.0+)\s*(?:-|–|to)\s*(0?\.\d+|1\.0+)", text, flags=re.IGNORECASE)
    if ci_m:
        lo, hi = float(ci_m.group(1)), float(ci_m.group(2))
        return auc_v, lo, hi, max(0.0, hi - lo)
    return auc_v, np.nan, np.nan, np.nan


def generate_multisummary_figure(
    all_df: pd.DataFrame,
    valid_df: pd.DataFrame,
    output_path: Path,
    target_unit: str = "pg/mL",
) -> None:
    fig, axes = plt.subplots(1, 3, figsize=(17, 5.5))
    counts = all_df["Disease_Model"].value_counts()
    axes[0].barh(counts.index[::-1], counts.values[::-1], color="#1565C0", edgecolor="#0D47A1")
    axes[0].set_title("A. Extracted Studies by Disease Model", fontsize=11, fontweight="bold")
    axes[0].set_xlabel("Studies")

    q_sub = valid_df[valid_df["Unit"] == target_unit].copy() if not valid_df.empty else pd.DataFrame()
    if not q_sub.empty:
        y_pos = np.arange(len(q_sub))
        axes[1].barh(y_pos, q_sub["Arm_Difference"], color="#00796B", edgecolor="#004D40")
        axes[1].set_yticks(y_pos)
        axes[1].set_yticklabels([f"{r['Study_ID']} ({r['Arm1_Stat_Type']})" for _, r in q_sub.iterrows()])
        axes[1].set_xlabel(f"Arm1 - Arm2 Estimate ({target_unit})")
    else:
        axes[1].text(0.5, 0.5, f"No validated '{target_unit}' rows", ha="center", va="center", transform=axes[1].transAxes)
    axes[1].set_title(f"B. Structured Arm Difference ({target_unit})", fontsize=11, fontweight="bold")

    roc_df = all_df.copy()
    if not roc_df.empty:
        roc_vals = roc_df["Diagnostic_Accuracy"].apply(parse_roc_auc)
        roc_df["ROC_AUC"], roc_df["AUC_CI_Low"], roc_df["AUC_CI_High"], _ = zip(*roc_vals)
        roc_sub = roc_df[roc_df["ROC_AUC"].notna()].reset_index(drop=True)
    else:
        roc_sub = pd.DataFrame()
    if not roc_sub.empty:
        for i, row in roc_sub.iterrows():
            auc = float(row["ROC_AUC"])
            lo = float(row["AUC_CI_Low"]) if pd.notna(row["AUC_CI_Low"]) else auc
            hi = float(row["AUC_CI_High"]) if pd.notna(row["AUC_CI_High"]) else auc
            axes[2].errorbar(x=auc, y=i, xerr=[[max(0.0, auc - lo)], [max(0.0, hi - auc)]], fmt="o", color="#D84315", ecolor="#4E342E", capsize=4)
        axes[2].axvline(0.5, linestyle="--", color="#78909C")
        axes[2].set_yticks(range(len(roc_sub)))
        axes[2].set_yticklabels(roc_sub["Study_ID"].tolist())
        axes[2].invert_yaxis()
        axes[2].set_xlim(0.4, 1.05)
    axes[2].set_title("C. Biomarker ROC-AUC Ranges", fontsize=11, fontweight="bold")

    plt.tight_layout()
    output_path.parent.mkdir(parents=True, exist_ok=True)
    plt.savefig(output_path, dpi=300, bbox_inches="tight")
    plt.close(fig)


def main() -> None:
    parser = argparse.ArgumentParser(description="Validate structured per-arm EREG extractions (no prose averaging).")
    parser.add_argument("--csv", type=Path, required=True)
    parser.add_argument("--out-dir", type=Path, default=Path("outputs/tables"))
    parser.add_argument("--unit", type=str, default="pg/mL")
    args = parser.parse_args()

    args.out_dir.mkdir(parents=True, exist_ok=True)
    df = pd.read_csv(args.csv, encoding="utf-8-sig")
    valid_df, quarantined_df = validate_and_compute_structured_metrics(df)

    valid_df.to_csv(args.out_dir / "parsed_ereg_metrics.csv", index=False)
    if not quarantined_df.empty:
        quarantined_df.to_csv(args.out_dir / "quarantined_extractions.csv", index=False)
        print(f"[WARN] Quarantined {len(quarantined_df)} ambiguous/incomplete extraction row(s).")

    generate_multisummary_figure(df, valid_df, args.out_dir / "ereg_multisummary.png", target_unit=args.unit)
    write_run_manifest(
        args.out_dir,
        script_name=Path(__file__).name,
        params=vars(args),
        input_paths=[args.csv],
    )


if __name__ == "__main__":
    main()
