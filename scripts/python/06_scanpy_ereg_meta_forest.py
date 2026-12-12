from __future__ import annotations

import argparse
from pathlib import Path
import matplotlib.pyplot as plt
from matplotlib.patches import Polygon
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

def dersimonian_laird_pool(yi: np.ndarray, sei: np.ndarray) -> dict[str, float]:
    k = len(yi)
    vi = np.maximum(sei ** 2, 1e-8)
    wi = 1.0 / vi
    sum_w = float(np.sum(wi))
    y_fe = float(np.sum(wi * yi) / sum_w)
    q_stat = float(np.sum(wi * (yi - y_fe) ** 2))
    df = max(k - 1, 0)
    c_denom = sum_w - (float(np.sum(wi ** 2)) / sum_w)
    tau2 = max(0.0, (q_stat - df) / c_denom) if (df > 0 and c_denom > 0) else 0.0
    wi_re = 1.0 / (vi + tau2)
    sum_w_re = float(np.sum(wi_re))
    y_re = float(np.sum(wi_re * yi) / sum_w_re)
    se_re = float(np.sqrt(1.0 / sum_w_re))
    z_val = y_re / se_re
    p_val = float(2.0 * stats.norm.sf(abs(z_val)))
    i2 = max(0.0, ((q_stat - df) / q_stat) * 100.0) if (df > 0 and q_stat > 0) else 0.0
    return {"k_datasets": k, "pooled_log2_fc": y_re, "se_pooled": se_re, "ci_low": y_re - 1.96 * se_re, "ci_high": y_re + 1.96 * se_re, "p_value": p_val, "tau2": tau2, "i2_pct": i2}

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
    alias_lower = {a.lower() for a in DEFAULT_GENE_ALIASES}
    effects = []

    for p in args.h5ad:
        if not p.exists():
            continue
        adata = sc.read_h5ad(p)
        d_col = args.donor_col or next(c for c in DEFAULT_DONOR_COLS if c in adata.obs.columns)
        c_col = args.condition_col or next(c for c in DEFAULT_CONDITION_COLS if c in adata.obs.columns)
        ct_col = args.celltype_col or next(c for c in DEFAULT_CELLTYPE_COLS if c in adata.obs.columns)
        target = adata.raw.to_adata() if (not args.no_raw and adata.raw is not None) else adata
        idx = next(i for i, vn in enumerate(target.var_names) if str(vn).lower() in alias_lower)
        vec = target[:, idx].X
        expr = (vec.toarray().ravel() if hasattr(vec, "toarray") else np.asarray(vec).ravel()).astype(float)

        df = pd.DataFrame({"donor_id": adata.obs[d_col].astype(str).values, "condition": adata.obs[c_col].astype(str).values, "cell_type": adata.obs[ct_col].astype(str).values, "ereg": expr})
        conds = [args.cond_1, args.cond_2] if (args.cond_1 and args.cond_2) else list(df["condition"].unique()[:2])
        sub = df[df["condition"].isin(conds)]
        pb_all = sub.groupby(["donor_id", "condition"], as_index=False).agg(m=("ereg", "mean")).assign(stratum="ALL_CELLS")
        pb_ct = sub.groupby(["cell_type", "donor_id", "condition"], as_index=False).agg(m=("ereg", "mean")).rename(columns={"cell_type": "stratum"})
        pb = pd.concat([pb_all, pb_ct], ignore_index=True)

        for s, grp in pb.groupby("stratum", sort=False):
            v1 = grp.loc[grp["condition"] == conds[0], "m"].to_numpy()
            v2 = grp.loc[grp["condition"] == conds[1], "m"].to_numpy()
            if len(v1) >= args.min_donors and len(v2) >= args.min_donors:
                m1, m2 = float(v1.mean()), float(v2.mean())
                se1 = float(v1.std(ddof=1)) / np.sqrt(len(v1))
                se2 = float(v2.std(ddof=1)) / np.sqrt(len(v2))
                lfc = float(np.log2((m1 + 1e-4) / (m2 + 1e-4)))
                se_lfc = max(float((1.0 / np.log(2.0)) * np.sqrt((se1 / (m1 + 1e-4)) ** 2 + (se2 / (m2 + 1e-4)) ** 2)), 0.05)
                effects.append({"h5ad_file": p.name, "stratum": s, "n_donors_1": len(v1), "n_donors_2": len(v2), "log2_fc": round(lfc, 4), "se_log2_fc": round(se_lfc, 4), "ci_low": round(lfc - 1.96 * se_lfc, 4), "ci_high": round(lfc + 1.96 * se_lfc, 4)})

    if not effects:
        return
    eff_df = pd.DataFrame(effects)
    eff_df.to_csv(args.out_dir / "ereg_dataset_effects.csv", index=False)

    meta_rows = []
    for s, grp in eff_df.groupby("stratum", sort=False):
        r = dersimonian_laird_pool(grp["log2_fc"].to_numpy(), grp["se_log2_fc"].to_numpy())
        meta_rows.append({"stratum": s, **{k: (round(v, 4) if isinstance(v, float) and k != "p_value" else v) for k, v in r.items()}})
    meta_df = pd.DataFrame(meta_rows)
    meta_df["fdr_bh"] = benjamini_hochberg(meta_df["p_value"].to_numpy())
    meta_df.to_csv(args.out_dir / "ereg_re_meta_analysis.csv", index=False)

    items = []
    for _, mr in meta_df.iterrows():
        s = mr["stratum"]
        for _, er in eff_df[eff_df["stratum"] == s].iterrows():
            items.append(("study", f"  {er['h5ad_file']} ({s})", er["log2_fc"], er["ci_low"], er["ci_high"]))
        items.append(("pooled", f"POOLED RE: {s} (k={int(mr['k_datasets'])})", mr["pooled_log2_fc"], mr["ci_low"], mr["ci_high"]))
    items = items[::-1]

    fig, ax = plt.subplots(figsize=(11, max(4.5, 0.48 * len(items) + 1.8)))
    ax.axvline(0.0, color="#37474F", linestyle="--")
    for idx, (rtype, lbl, est, lo, hi) in enumerate(items):
        if rtype == "study":
            ax.plot([lo, hi], [idx, idx], color="#455A64")
            ax.plot(est, idx, marker="s", color="#1565C0")
        else:
            ax.add_patch(Polygon([[lo, idx], [est, idx + 0.25], [hi, idx], [est, idx - 0.25]], closed=True, facecolor="#C62828", edgecolor="#7F0000"))
    ax.set_yticks(range(len(items)))
    ax.set_yticklabels([x[1] for x in items], fontsize=8.5)
    ax.set_xlabel("Donor Pseudo-Bulk log2FC (95% CI)")
    plt.tight_layout()
    plt.savefig(args.out_dir / "ereg_re_meta_forest.png", dpi=300, bbox_inches="tight")
    plt.close(fig)

if __name__ == "__main__":
    main()
