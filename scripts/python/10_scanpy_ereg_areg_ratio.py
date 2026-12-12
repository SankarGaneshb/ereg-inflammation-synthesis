from __future__ import annotations

import argparse
from pathlib import Path
from typing import Sequence

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import scanpy as sc
from scipy import stats


EREG_ALIASES: list[str] = [
    "EREG",
    "Ereg",
    "ENSG00000124882",
    "ENSMUSG00000029377",
    "Epiregulin",
    "epiregulin",
    "EPR",
]

AREG_ALIASES: list[str] = [
    "AREG",
    "Areg",
    "ENSG00000109321",
    "ENSMUSG00000029378",
    "Amphiregulin",
    "amphiregulin",
    "AR",
]

DEFAULT_CELLTYPE_COLS: list[str] = [
    "cell_type",
    "celltype",
    "cluster",
    "cell_cluster",
    "major_cell_type",
    "annot",
    "annotation",
    "leiden",
    "louvain",
]

DEFAULT_CONDITION_COLS: list[str] = [
    "condition",
    "disease",
    "disease_state",
    "tissue_state",
    "lesion_status",
    "group",
    "status",
]

DEFAULT_DONOR_COLS: list[str] = [
    "donor_id",
    "donor",
    "patient_id",
    "patient",
    "sample_id",
    "sample",
    "subject_id",
    "orig.ident",
]


def resolve_column(df: pd.DataFrame, preferred: str | None, fallbacks: Sequence[str], label: str) -> str:
    if preferred:
        if preferred not in df.columns:
            raise KeyError(f"{label} column '{preferred}' not found. Available: {list(df.columns)}")
        return preferred
    for col in fallbacks:
        if col in df.columns:
            return col
    raise KeyError(f"Could not auto-detect {label} column. Pass it explicitly. Available: {list(df.columns)}")


def resolve_gene_vector(
    adata: sc.AnnData,
    aliases: Sequence[str],
    gene_label: str,
    use_raw: bool = True,
) -> tuple[np.ndarray, str, str]:
    alias_lower = {a.lower() for a in aliases}
    sources: list[tuple[str, sc.AnnData]] = []
    if use_raw and adata.raw is not None:
        sources.append(("adata.raw", adata.raw.to_adata()))
    sources.append(("adata.X", adata))

    for src_name, target in sources:
        for idx, var_name in enumerate(target.var_names):
            if str(var_name).lower() in alias_lower:
                vec = target[:, idx].X
                arr = vec.toarray().ravel() if hasattr(vec, "toarray") else np.asarray(vec).ravel()
                return arr.astype(float), str(var_name), src_name

        for col in target.var.columns:
            for pos, g_val in enumerate(target.var[col].astype(str)):
                if g_val.strip().lower() in alias_lower:
                    vec = target[:, pos].X
                    arr = vec.toarray().ravel() if hasattr(vec, "toarray") else np.asarray(vec).ravel()
                    return arr.astype(float), f"{g_val} (var[{col}])", src_name

    raise KeyError(f"Gene {gene_label} / aliases {list(aliases)} not found in adata or adata.raw.")


def benjamini_hochberg(pvals: np.ndarray) -> np.ndarray:
    p = np.asarray(pvals, dtype=float)
    q = np.full(p.shape, np.nan, dtype=float)
    valid = ~np.isnan(p)
    if not np.any(valid):
        return q
    pv = p[valid]
    m = len(pv)
    order = np.argsort(pv)
    raw_sorted = pv[order] * m / np.arange(1, m + 1, dtype=float)
    adj_sorted = np.minimum.accumulate(raw_sorted[::-1])[::-1]
    q_valid = np.empty(m, dtype=float)
    q_valid[order] = np.clip(adj_sorted, 0.0, 1.0)
    q[valid] = q_valid
    return q


def compute_donor_ereg_areg_ratios(
    df: pd.DataFrame,
    h5ad_name: str,
    ereg_matched: str,
    areg_matched: str,
    cond_a: str | None = None,
    cond_b: str | None = None,
    min_donors: int = 3,
    pseudocount: float = 1e-4,
) -> tuple[pd.DataFrame, pd.DataFrame]:
    """Compute donor-level EREG, AREG, and EREG/AREG ratios across ALL_CELLS and each cell type."""
    present_conds = [c for c in df["condition"].dropna().unique() if str(c).strip() != ""]
    if cond_a and cond_b:
        c1, c2 = cond_a, cond_b
    elif len(present_conds) >= 2:
        c1, c2 = str(present_conds[0]), str(present_conds[1])
    else:
        return pd.DataFrame(), pd.DataFrame()

    sub = df[df["condition"].isin([c1, c2])].copy()

    pb_all = (
        sub.groupby(["donor_id", "condition"], as_index=False)
        .agg(
            n_cells=("ereg", "count"),
            donor_mean_ereg=("ereg", "mean"),
            donor_mean_areg=("areg", "mean"),
            pct_ereg_pos=("ereg", lambda x: float(np.mean(np.asarray(x) > 0) * 100.0)),
            pct_areg_pos=("areg", lambda x: float(np.mean(np.asarray(x) > 0) * 100.0)),
        )
    )
    pb_all["stratum"] = "ALL_CELLS"

    pb_ct = (
        sub.groupby(["cell_type", "donor_id", "condition"], as_index=False)
        .agg(
            n_cells=("ereg", "count"),
            donor_mean_ereg=("ereg", "mean"),
            donor_mean_areg=("areg", "mean"),
            pct_ereg_pos=("ereg", lambda x: float(np.mean(np.asarray(x) > 0) * 100.0)),
            pct_areg_pos=("areg", lambda x: float(np.mean(np.asarray(x) > 0) * 100.0)),
        )
    )
    pb_ct["stratum"] = pb_ct["cell_type"].astype(str)
    pb_ct = pb_ct.drop(columns=["cell_type"])

    pb_df = pd.concat([pb_all, pb_ct], ignore_index=True)
    pb_df["ereg_to_areg_ratio"] = (
        (pb_df["donor_mean_ereg"].astype(float) + pseudocount)
        / (pb_df["donor_mean_areg"].astype(float) + pseudocount)
    )
    pb_df["log2_ereg_to_areg_ratio"] = np.log2(pb_df["ereg_to_areg_ratio"].astype(float))
    pb_df["dominance_state"] = np.where(
        pb_df["ereg_to_areg_ratio"] > 1.0,
        "EREG_Dominant",
        np.where(pb_df["ereg_to_areg_ratio"] < 1.0, "AREG_Dominant", "Equal"),
    )
    pb_df.insert(0, "areg_gene", areg_matched)
    pb_df.insert(0, "ereg_gene", ereg_matched)
    pb_df.insert(0, "h5ad_file", h5ad_name)

    comp_rows: list[dict[str, object]] = []
    for stratum, sgrp in pb_df.groupby("stratum", sort=False):
        g1 = sgrp[sgrp["condition"] == c1]
        g2 = sgrp[sgrp["condition"] == c2]
        n1, n2 = len(g1), len(g2)
        if n1 < min_donors or n2 < min_donors:
            continue

        r1 = g1["ereg_to_areg_ratio"].to_numpy(dtype=float)
        r2 = g2["ereg_to_areg_ratio"].to_numpy(dtype=float)
        e1 = g1["donor_mean_ereg"].to_numpy(dtype=float)
        e2 = g2["donor_mean_ereg"].to_numpy(dtype=float)
        a1 = g1["donor_mean_areg"].to_numpy(dtype=float)
        a2 = g2["donor_mean_areg"].to_numpy(dtype=float)

        m_r1, m_r2 = float(np.mean(r1)), float(np.mean(r2))
        ratio_1_vs_2 = float(m_r1 / m_r2) if m_r2 > 0 else np.nan
        log2_ratio_fc = float(np.log2(ratio_1_vs_2)) if (np.isfinite(ratio_1_vs_2) and ratio_1_vs_2 > 0) else np.nan

        u_ratio, p_ratio = stats.mannwhitneyu(r1, r2, alternative="two-sided")
        _, p_ereg = stats.mannwhitneyu(e1, e2, alternative="two-sided")
        _, p_areg = stats.mannwhitneyu(a1, a2, alternative="two-sided")

        comp_rows.append(
            {
                "h5ad_file": h5ad_name,
                "stratum": stratum,
                "condition_1": c1,
                "condition_2": c2,
                "n_donors_1": n1,
                "n_donors_2": n2,
                "mean_ereg_1": round(float(np.mean(e1)), 4),
                "mean_ereg_2": round(float(np.mean(e2)), 4),
                "p_ereg": float(p_ereg),
                "mean_areg_1": round(float(np.mean(a1)), 4),
                "mean_areg_2": round(float(np.mean(a2)), 4),
                "p_areg": float(p_areg),
                "mean_ratio_1": round(m_r1, 4),
                "mean_ratio_2": round(m_r2, 4),
                "ratio_1_vs_2": round(ratio_1_vs_2, 4) if np.isfinite(ratio_1_vs_2) else np.nan,
                "log2_ratio_fc_1_vs_2": round(log2_ratio_fc, 4) if np.isfinite(log2_ratio_fc) else np.nan,
                "mwu_u_ratio": float(u_ratio),
                "p_ratio": float(p_ratio),
            }
        )

    comp_df = pd.DataFrame(comp_rows)
    if not comp_df.empty:
        comp_df["fdr_bh_ratio"] = benjamini_hochberg(comp_df["p_ratio"].to_numpy(dtype=float))
        comp_df["fdr_bh_ereg"] = benjamini_hochberg(comp_df["p_ereg"].to_numpy(dtype=float))
        comp_df["fdr_bh_areg"] = benjamini_hochberg(comp_df["p_areg"].to_numpy(dtype=float))

    return pb_df, comp_df


def generate_ratio_summary_plot(comp_df: pd.DataFrame, out_path: Path) -> None:
    if comp_df.empty:
        return

    plot_df = comp_df.iloc[::-1].reset_index(drop=True)
    y_pos = np.arange(len(plot_df))
    labels = [f"{r['h5ad_file']} | {r['stratum']}" for _, r in plot_df.iterrows()]

    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(13.5, max(4.2, 0.52 * len(plot_df) + 1.8)), sharey=True)

    # Panel A: log2 fold-change of EREG/AREG ratio (Condition 1 vs Condition 2)
    l2_vals = plot_df["log2_ratio_fc_1_vs_2"].to_numpy(dtype=float)
    colors_a = ["#C62828" if v >= 0 else "#1565C0" for v in np.nan_to_num(l2_vals, nan=0.0)]
    ax1.barh(y_pos, l2_vals, color=colors_a, edgecolor="#263238", linewidth=0.7)
    ax1.axvline(0.0, color="#37474F", linestyle="--", linewidth=1.1)
    ax1.set_yticks(y_pos)
    ax1.set_yticklabels(labels, fontsize=8.5)
    ax1.set_xlabel("log2 Fold-Change of (EREG / AREG) Ratio [Cond 1 vs Cond 2]")
    ax1.set_title("A. Shift in EREG/AREG Ratio Across Conditions", fontsize=10.5, fontweight="bold")

    # Panel B: -log10(FDR) for EREG/AREG ratio difference
    fdr_vals = np.clip(plot_df["fdr_bh_ratio"].to_numpy(dtype=float), 1e-300, 1.0)
    neg_log10_fdr = -np.log10(fdr_vals)
    colors_b = ["#2E7D32" if q < 0.05 else "#90A4AE" for q in plot_df["fdr_bh_ratio"].to_numpy(dtype=float)]
    ax2.barh(y_pos, neg_log10_fdr, color=colors_b, edgecolor="#263238", linewidth=0.7)
    ax2.axvline(-np.log10(0.05), color="#D84315", linestyle="--", linewidth=1.1, label="FDR = 0.05")
    ax2.set_xlabel("-log10(BH FDR) for EREG/AREG Ratio")
    ax2.set_title("B. Statistical Significance (-log10 FDR)", fontsize=10.5, fontweight="bold")
    ax2.legend(loc="lower right", fontsize=8.5)

    plt.tight_layout()
    out_path.parent.mkdir(parents=True, exist_ok=True)
    plt.savefig(out_path, dpi=300, bbox_inches="tight")
    plt.close(fig)


def main() -> None:
    parser = argparse.ArgumentParser(
        description="Compute donor-level pseudo-bulk EREG and AREG expression and EREG/AREG ratios across cell types."
    )
    parser.add_argument("--h5ad", nargs="+", type=Path, required=True, help="One or more .h5ad files.")
    parser.add_argument("--donor-col", type=str, default=None, help="Column in adata.obs identifying donor/sample.")
    parser.add_argument("--condition-col", type=str, default=None, help="Column in adata.obs identifying condition.")
    parser.add_argument("--celltype-col", type=str, default=None, help="Column in adata.obs identifying cell type.")
    parser.add_argument("--cond-1", type=str, default=None, help="Condition 1 label (e.g., RA or Lesional).")
    parser.add_argument("--cond-2", type=str, default=None, help="Condition 2 label (e.g., OA or Non_Lesional).")
    parser.add_argument("--min-donors", type=int, default=3, help="Minimum donors per condition within a stratum.")
    parser.add_argument("--pseudocount", type=float, default=1e-4, help="Pseudocount for safe EREG/AREG ratio calculation.")
    parser.add_argument("--no-raw", action="store_true", help="Use adata.X instead of adata.raw if present.")
    parser.add_argument("--out-dir", type=Path, default=Path("outputs/tables"), help="Output directory.")
    args = parser.parse_args()

    args.out_dir.mkdir(parents=True, exist_ok=True)
    all_pb: list[pd.DataFrame] = []
    all_comp: list[pd.DataFrame] = []

    for h5_path in args.h5ad:
        if not h5_path.exists():
            print(f"[WARN] File not found: {h5_path}")
            continue
        adata = sc.read_h5ad(h5_path)
        d_col = resolve_column(adata.obs, args.donor_col, DEFAULT_DONOR_COLS, "donor")
        c_col = resolve_column(adata.obs, args.condition_col, DEFAULT_CONDITION_COLS, "condition")
        ct_col = resolve_column(adata.obs, args.celltype_col, DEFAULT_CELLTYPE_COLS, "celltype")

        ereg_vec, ereg_matched, _ = resolve_gene_vector(adata, EREG_ALIASES, "EREG", use_raw=not args.no_raw)
        areg_vec, areg_matched, _ = resolve_gene_vector(adata, AREG_ALIASES, "AREG", use_raw=not args.no_raw)

        work_df = pd.DataFrame(
            {
                "donor_id": adata.obs[d_col].astype(str).fillna("Unknown").values,
                "condition": adata.obs[c_col].astype(str).fillna("Unknown").values,
                "cell_type": adata.obs[ct_col].astype(str).fillna("Unknown").values,
                "ereg": ereg_vec,
                "areg": areg_vec,
            }
        )

        pb_df, comp_df = compute_donor_ereg_areg_ratios(
            df=work_df,
            h5ad_name=h5_path.name,
            ereg_matched=ereg_matched,
            areg_matched=areg_matched,
            cond_a=args.cond_1,
            cond_b=args.cond_2,
            min_donors=args.min_donors,
            pseudocount=args.pseudocount,
        )
        if not pb_df.empty:
            all_pb.append(pb_df)
        if not comp_df.empty:
            all_comp.append(comp_df)

    if all_pb:
        pb_out = args.out_dir / "ereg_areg_donor_pseudobulk.csv"
        pd.concat(all_pb, ignore_index=True).to_csv(pb_out, index=False)
        print(f"Saved donor pseudo-bulk EREG/AREG table to: {pb_out}")

    if all_comp:
        comp_combined = pd.concat(all_comp, ignore_index=True)
        comp_out = args.out_dir / "ereg_areg_ratio_comparisons.csv"
        comp_combined.to_csv(comp_out, index=False)

        fig_out = args.out_dir / "ereg_areg_ratio_summary.png"
        generate_ratio_summary_plot(comp_combined, fig_out)

        print("\n=== EREG / AREG Ratio Condition Comparisons ===")
        print(
            comp_combined[
                [
                    "h5ad_file",
                    "stratum",
                    "mean_ereg_1",
                    "mean_areg_1",
                    "mean_ratio_1",
                    "mean_ratio_2",
                    "log2_ratio_fc_1_vs_2",
                    "p_ratio",
                    "fdr_bh_ratio",
                ]
            ].to_string(index=False)
        )
        print(f"\nSaved ratio comparisons to: {comp_out}")
        print(f"Saved summary plot to: {fig_out}")
    else:
        print("No valid condition comparisons met --min-donors threshold.")


if __name__ == "__main__":
    main()