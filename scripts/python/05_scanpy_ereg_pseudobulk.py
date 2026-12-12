from __future__ import annotations

import argparse
from pathlib import Path
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import scanpy as sc
from scipy import stats

DEFAULT_GENE_ALIASES = ["EREG", "Ereg", "ENSG00000124882", "ENSMUSG00000029377", "Epiregulin", "epiregulin", "EPR"]
DEFAULT_CELLTYPE_COLS = ["cell_type", "celltype", "cluster", "major_cell_type", "annotation", "leiden"]
DEFAULT_CONDITION_COLS = ["condition", "disease", "disease_state", "lesion_status", "group", "status"]
DEFAULT_DONOR_COLS = ["donor_id", "donor", "patient_id", "patient", "sample_id", "sample", "orig.ident"]

def benjamini_hochberg(pvals: np.ndarray) -> np.ndarray:
    p = np.asarray(pvals, dtype=float)
    q = np.full(p.shape, np.nan)
    v = ~np.isnan(p)
    if not np.any(v):
        return q
    pv = p[v]
    m = len(pv)
    order = np.argsort(pv)
    raw_sorted = pv[order] * m / np.arange(1, m + 1, dtype=float)
    adj_sorted = np.minimum.accumulate(raw_sorted[::-1])[::-1]
    q_valid = np.empty(m, dtype=float)
    q_valid[order] = np.clip(adj_sorted, 0.0, 1.0)
    q[v] = q_valid
    return q

def resolve_gene_vector(adata: sc.AnnData, use_raw: bool = True) -> np.ndarray:
    alias_lower = {a.lower() for a in DEFAULT_GENE_ALIASES}
    sources = [adata.raw.to_adata()] if (use_raw and adata.raw is not None) else []
    sources.append(adata)
    for target in sources:
        for idx, vn in enumerate(target.var_names):
            if str(vn).lower() in alias_lower:
                vec = target[:, idx].X
                return (vec.toarray().ravel() if hasattr(vec, "toarray") else np.asarray(vec).ravel()).astype(float)
    raise KeyError("EREG not found in dataset.")

def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--h5ad", nargs="+", type=Path, required=True)
    parser.add_argument("--donor-col", type=str, default=None)
    parser.add_argument("--condition-col", type=str, default=None)
    parser.add_argument("--celltype-col", type=str, default=None)
    parser.add_argument("--cond-1", type=str, default=None)
    parser.add_argument("--cond-2", type=str, default=None)
    parser.add_argument("--min-donors", type=int, default=3)
    parser.add_argument("--no-raw", action="store_true")
    parser.add_argument("--out-dir", type=Path, default=Path("outputs/tables"))
    args = parser.parse_args()

    args.out_dir.mkdir(parents=True, exist_ok=True)
    all_pb, all_comp = [], []

    for p in args.h5ad:
        if not p.exists():
            continue
        adata = sc.read_h5ad(p)
        d_col = args.donor_col or next(c for c in DEFAULT_DONOR_COLS if c in adata.obs.columns)
        c_col = args.condition_col or next(c for c in DEFAULT_CONDITION_COLS if c in adata.obs.columns)
        ct_col = args.celltype_col or next(c for c in DEFAULT_CELLTYPE_COLS if c in adata.obs.columns)
        expr = resolve_gene_vector(adata, not args.no_raw)

        df = pd.DataFrame({
            "donor_id": adata.obs[d_col].astype(str).values,
            "condition": adata.obs[c_col].astype(str).values,
            "cell_type": adata.obs[ct_col].astype(str).values,
            "ereg": expr,
        })
        conds = [args.cond_1, args.cond_2] if (args.cond_1 and args.cond_2) else list(df["condition"].unique()[:2])
        sub = df[df["condition"].isin(conds)]

        pb_all = sub.groupby(["donor_id", "condition"], as_index=False).agg(donor_mean_ereg=("ereg", "mean"), n_cells=("ereg", "count"))
        pb_all["stratum"] = "ALL_CELLS"
        pb_ct = sub.groupby(["cell_type", "donor_id", "condition"], as_index=False).agg(donor_mean_ereg=("ereg", "mean"), n_cells=("ereg", "count"))
        pb_ct["stratum"] = pb_ct["cell_type"]
        pb = pd.concat([pb_all, pb_ct.drop(columns=["cell_type"])], ignore_index=True)
        pb.insert(0, "h5ad_file", p.name)
        all_pb.append(pb)

        rows = []
        for s, grp in pb.groupby("stratum", sort=False):
            v1 = grp.loc[grp["condition"] == conds[0], "donor_mean_ereg"].to_numpy()
            v2 = grp.loc[grp["condition"] == conds[1], "donor_mean_ereg"].to_numpy()
            if len(v1) >= args.min_donors and len(v2) >= args.min_donors:
                u, pv = stats.mannwhitneyu(v1, v2, alternative="two-sided")
                m1, m2 = float(v1.mean()), float(v2.mean())
                rows.append({"h5ad_file": p.name, "stratum": s, "condition_1": conds[0], "condition_2": conds[1], "n_donors_1": len(v1), "n_donors_2": len(v2), "donor_mean_1": round(m1, 4), "donor_mean_2": round(m2, 4), "log2_fc_1_vs_2": round(float(np.log2((m1 + 1e-4) / (m2 + 1e-4))), 4), "p_value": float(pv)})
        if rows:
            cdf = pd.DataFrame(rows)
            cdf["fdr_bh"] = benjamini_hochberg(cdf["p_value"].to_numpy())
            cdf["neg_log10_fdr"] = np.round(-np.log10(np.clip(cdf["fdr_bh"].to_numpy(), 1e-300, 1.0)), 4)
            all_comp.append(cdf)

    if all_pb:
        pd.concat(all_pb, ignore_index=True).to_csv(args.out_dir / "ereg_donor_pseudobulk_values.csv", index=False)
    if all_comp:
        comp_df = pd.concat(all_comp, ignore_index=True)
        comp_df.to_csv(args.out_dir / "ereg_pseudobulk_condition_comparisons.csv", index=False)
        plot_df = comp_df.iloc[::-1].reset_index(drop=True)
        fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(13, max(4.2, 0.55 * len(plot_df) + 1.8)), sharey=True)
        y = np.arange(len(plot_df))
        ax1.barh(y, plot_df["log2_fc_1_vs_2"], color=["#C62828" if x >= 0 else "#1565C0" for x in plot_df["log2_fc_1_vs_2"]])
        ax1.axvline(0.0, color="#37474F", linestyle="--")
        ax1.set_yticks(y)
        ax1.set_yticklabels([f"{r['h5ad_file']} | {r['stratum']}" for _, r in plot_df.iterrows()])
        ax1.set_title("A. Pseudo-Bulk log2FC")
        ax2.barh(y, plot_df["neg_log10_fdr"], color=["#2E7D32" if q < 0.05 else "#90A4AE" for q in plot_df["fdr_bh"]])
        ax2.axvline(-np.log10(0.05), color="#D84315", linestyle="--")
        ax2.set_title("B. -log10(FDR)")
        plt.tight_layout()
        plt.savefig(args.out_dir / "ereg_pseudobulk_fc_fdr.png", dpi=300, bbox_inches="tight")
        plt.close(fig)

if __name__ == "__main__":
    main()
