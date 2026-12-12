from __future__ import annotations

import argparse
from pathlib import Path
import numpy as np
import pandas as pd
import scanpy as sc
from scipy import stats

DEFAULT_GENE_ALIASES = ["EREG", "Ereg", "ENSG00000124882", "ENSMUSG00000029377", "Epiregulin", "epiregulin", "EPR"]
DEFAULT_CELLTYPE_COLS = ["cell_type", "celltype", "cluster", "major_cell_type", "annotation", "leiden"]
DEFAULT_CONDITION_COLS = ["condition", "disease", "disease_state", "lesion_status", "group", "status"]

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

def resolve_gene_vector(adata: sc.AnnData, use_raw: bool = True) -> tuple[np.ndarray, str]:
    alias_lower = {a.lower() for a in DEFAULT_GENE_ALIASES}
    sources = [adata.raw.to_adata()] if (use_raw and adata.raw is not None) else []
    sources.append(adata)
    for target in sources:
        for idx, vn in enumerate(target.var_names):
            if str(vn).lower() in alias_lower:
                vec = target[:, idx].X
                return (vec.toarray().ravel() if hasattr(vec, "toarray") else np.asarray(vec).ravel()).astype(float), str(vn)
    raise KeyError("EREG not found in dataset.")

def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--h5ad", nargs="+", type=Path, required=True)
    parser.add_argument("--celltype-col", type=str, default=None)
    parser.add_argument("--condition-col", type=str, default=None)
    parser.add_argument("--cond-1", type=str, default=None)
    parser.add_argument("--cond-2", type=str, default=None)
    parser.add_argument("--min-cells", type=int, default=3)
    parser.add_argument("--no-raw", action="store_true")
    parser.add_argument("--out-dir", type=Path, default=Path("outputs/tables"))
    args = parser.parse_args()

    args.out_dir.mkdir(parents=True, exist_ok=True)
    ct_all, cond_all = [], []
    for p in args.h5ad:
        if not p.exists():
            continue
        adata = sc.read_h5ad(p)
        ct_col = args.celltype_col or next(c for c in DEFAULT_CELLTYPE_COLS if c in adata.obs.columns)
        expr, gene = resolve_gene_vector(adata, not args.no_raw)
        df = pd.DataFrame({"cell_type": adata.obs[ct_col].astype(str).values, "ereg": expr})

        groups = [(ct, g["ereg"].to_numpy()) for ct, g in df.groupby("cell_type", sort=False) if len(g) >= args.min_cells]
        if len(groups) >= 2:
            kw_h, kw_p = stats.kruskal(*[arr for _, arr in groups])
            rows = []
            for i in range(len(groups)):
                for j in range(i + 1, len(groups)):
                    g1, a = groups[i]
                    g2, b = groups[j]
                    u, pv = stats.mannwhitneyu(a, b, alternative="two-sided")
                    rows.append({"h5ad_file": p.name, "group_1": g1, "group_2": g2, "mean_1": round(float(a.mean()), 4), "mean_2": round(float(b.mean()), 4), "kruskal_h": round(float(kw_h), 4), "kruskal_p": float(kw_p), "mwu_u": float(u), "p_value": float(pv)})
            out_ct = pd.DataFrame(rows)
            out_ct["fdr_bh"] = benjamini_hochberg(out_ct["p_value"].to_numpy())
            ct_all.append(out_ct)

        c_col = args.condition_col or next((c for c in DEFAULT_CONDITION_COLS if c in adata.obs.columns), None)
        if c_col:
            df["condition"] = adata.obs[c_col].astype(str).values
            conds = [args.cond_1, args.cond_2] if (args.cond_1 and args.cond_2) else list(df["condition"].unique()[:2])
            if len(conds) == 2:
                c_rows = []
                for strat, sub in [("ALL_CELLS", df)] + list(df.groupby("cell_type", sort=False)):
                    x1 = sub.loc[sub["condition"] == conds[0], "ereg"].to_numpy()
                    x2 = sub.loc[sub["condition"] == conds[1], "ereg"].to_numpy()
                    if len(x1) >= args.min_cells and len(x2) >= args.min_cells:
                        u, pv = stats.mannwhitneyu(x1, x2, alternative="two-sided")
                        c_rows.append({"h5ad_file": p.name, "stratum": str(strat), "condition_1": conds[0], "condition_2": conds[1], "mean_1": round(float(x1.mean()), 4), "mean_2": round(float(x2.mean()), 4), "mwu_u": float(u), "p_value": float(pv)})
                if c_rows:
                    out_c = pd.DataFrame(c_rows)
                    out_c["fdr_bh"] = benjamini_hochberg(out_c["p_value"].to_numpy())
                    cond_all.append(out_c)

    if ct_all:
        pd.concat(ct_all, ignore_index=True).to_csv(args.out_dir / "ereg_celltype_comparisons.csv", index=False)
    if cond_all:
        pd.concat(cond_all, ignore_index=True).to_csv(args.out_dir / "ereg_condition_comparisons.csv", index=False)

if __name__ == "__main__":
    main()
