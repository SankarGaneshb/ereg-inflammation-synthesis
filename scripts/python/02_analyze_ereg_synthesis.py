from __future__ import annotations

import argparse
from pathlib import Path
import re
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

def parse_quantitative_entry(text: str) -> tuple[list[float], float, str]:
    if not isinstance(text, str) or text.strip().upper() in {"", "NR", "NA", "NONE", "NAN"}:
        return [], np.nan, "NA"
    unit = "Other/Unlabeled"
    if re.search(r"\bpg\s*/\s*m[lL]\b", text):
        unit = "pg/mL"
    elif re.search(r"\bng\s*/\s*m[lL]\b", text):
        unit = "ng/mL"
    elif re.search(r"\blog2\s*fc\b|\bfold\s*change\b", text, flags=re.IGNORECASE):
        unit = "Log2FC"

    without_ci = re.sub(r"95%\s*CI\s*[:=]?\s*[\d.\s\-–to]+", " ", text, flags=re.IGNORECASE)
    without_p = re.sub(r"\bp\s*[<=>]\s*0?\.\d+(?:e[-+]?\d+)?", " ", without_ci, flags=re.IGNORECASE)
    values = [float(t) for t in re.findall(r"(?<![A-Za-z0-9_.])[-+]?\d+(?:\.\d+)?", without_p)]
    return values, (float(np.mean(values)) if values else np.nan), unit

def parse_roc_auc(text: str) -> tuple[float, float, float, float]:
    if not isinstance(text, str) or text.strip().upper() in {"", "NR", "NA", "NONE", "NAN"}:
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

def enrich_dataframe(df: pd.DataFrame) -> pd.DataFrame:
    out = df.copy()
    qp = out["EREG_Quantitative_Values"].apply(parse_quantitative_entry)
    out["Parsed_Quant_List"] = [",".join(f"{x:g}" for x in item[0]) if item[0] else "NR" for item in qp]
    out["Parsed_Quant_Mean"] = [item[1] for item in qp]
    out["Parsed_Quant_Unit"] = [item[2] for item in qp]
    rp = out["Diagnostic_Accuracy"].apply(parse_roc_auc)
    out["ROC_AUC"], out["AUC_CI_Low"], out["AUC_CI_High"], out["AUC_CI_Width"] = zip(*rp)
    return out

def generate_multisummary_figure(df: pd.DataFrame, output_path: Path, target_unit: str = "pg/mL") -> None:
    fig, axes = plt.subplots(1, 3, figsize=(17, 5.5))
    counts = df["Disease_Model"].value_counts()
    axes[0].barh(counts.index[::-1], counts.values[::-1], color="#1565C0", edgecolor="#0D47A1")
    axes[0].set_title("A. Studies by Disease Model", fontsize=11, fontweight="bold")
    axes[0].set_xlabel("Extracted Studies")

    q_sub = df[(df["Parsed_Quant_Unit"] == target_unit) & df["Parsed_Quant_Mean"].notna()]
    if not q_sub.empty:
        q_means = q_sub.groupby("Disease_Model")["Parsed_Quant_Mean"].mean().sort_values(ascending=True)
        axes[1].barh(q_means.index, q_means.values, color="#00796B", edgecolor="#004D40")
        axes[1].set_xlabel(f"Mean Parsed Value ({target_unit})")
    else:
        axes[1].text(0.5, 0.5, f"No '{target_unit}' values", ha="center", va="center", transform=axes[1].transAxes)
    axes[1].set_title(f"B. Mean Parsed EREG ({target_unit})", fontsize=11, fontweight="bold")

    roc_sub = df[df["ROC_AUC"].notna()].reset_index(drop=True)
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
    parser = argparse.ArgumentParser()
    parser.add_argument("--csv", type=Path, required=True)
    parser.add_argument("--out-dir", type=Path, default=Path("outputs/tables"))
    parser.add_argument("--unit", type=str, default="pg/mL")
    args = parser.parse_args()

    enriched = enrich_dataframe(pd.read_csv(args.csv, dtype=str))
    args.out_dir.mkdir(parents=True, exist_ok=True)
    enriched.to_csv(args.out_dir / "parsed_ereg_metrics.csv", index=False)
    generate_multisummary_figure(enriched, args.out_dir / "ereg_multisummary.png", target_unit=args.unit)
    print(f"Saved parsed metrics and summary plot to {args.out_dir}")

if __name__ == "__main__":
    main()
