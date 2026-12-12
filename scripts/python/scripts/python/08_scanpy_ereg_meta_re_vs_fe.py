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

def pool_re_and_fe(yi: np.ndarray, sei: np.ndarray) -> dict[str, float]:
    k = len(yi)
    vi = np.maximum(sei ** 2, 1e-8)
    wi = 1.0 / vi
    sum_w_fe = float(np.sum(wi))
    y_fe = float(np.sum(wi * yi) / sum_w_fe)
    se_fe = float(np.sqrt(1.0 / sum_w_fe))
    p_fe = float(2.0 * stats.norm.sf(abs(y_fe / se_fe)))

    q_stat = float(np.sum(wi * (yi - y_fe) ** 2))
    df = max(k - 1, 0)
    c_denom = sum_w_fe - (float(np.sum(wi ** 2)) / sum_w_fe)
    tau2 = max(0.0, (q_stat - df) / c_denom) if (df > 0 and c_denom > 0) else 0.0

    wi_re = 1.0 / (vi + tau2)
    sum_w_re = float(np.sum(wi_re))
    y_re = float(np.sum(wi_re * yi) / sum_w_re)
    se_re = float(np.sqrt(1.0 / sum_w_re))
    p_re = float(2.0 * stats.norm.sf(abs(y_re / se_re)))
    i2 = max(0.0, ((q_stat - df) / q_stat) * 100.0) if (df > 0 and q_stat > 0) else 0.0

    return {
        "k_datasets": k,
        "re_log2_fc": y_re, "re_ci_low": y_re - 1.96 * se_re, "re_ci_high": y_re + 1.96 * se_re, "re_p": p_re,
        "fe_log2_fc": y_fe, "fe_ci_low": y_fe - 1.96 * se_fe, "fe_ci_high": y_fe + 1.96 * se_fe, "fe_p": p_fe,
        "re_minus_fe_log2_fc": y_re - y_fe, "tau2": tau2, "i2_pct": i2,
        "sum_w_re": sum_w_re, "sum_w_fe": sum_w_fe,
    }

def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--h5ad", nargs="+", type=Path, required=True)
    parser.add_argument("--subgroup-map", nargs="*", default=[])
    parser.add_argument("--donor-col", type=str, default=None)
    parser.add_argument("--condition-col", type=str, default=None)
    parser.add_argument("--celltype-col", type=str, default=None)
    parser.add_argument("--cond-1", type=str, default=None)
    parser.add_argument("--cond-2", type=str, default=None)
    parser.add_argument("--min-donors", type=int, default=3)
    parser.add_argument("--alpha", type=float, default=0.05)
    parser.add_argument("--no-raw", action="store_true")
    parser.add_argument("--out-dir", type=Path, default=Path("outputs/tables"))
    args = parser.parse_args()

    sg_map = {}
    for item in args.subgroup_map:
        k, v = item.split("=", 1) if "=" in item else item.split(":", 1)
        sg_map[Path(k.strip()).name] = v.strip()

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
                effects.append({"h5ad_file": p.name, "subgroup": sg_map.get(p.name, p.stem), "stratum": s, "log2_fc": round(lfc, 4), "se_log2_fc": round(se_lfc, 4)})

    if not effects:
        return
    eff_df = pd.DataFrame(effects)
    sg_rows, q_rows = [], []
    for stratum, sgrp in eff_df.groupby("stratum", sort=False):
        recs = []
        for sg, ggrp in sgrp.groupby("subgroup", sort=False):
            r = pool_re_and_fe(ggrp["log2_fc"].to_numpy(), ggrp["se_log2_fc"].to_numpy())
            sg_rows.append({"stratum": stratum, "subgroup": sg, **{k: (round(v, 4) if isinstance(v, float) and not k.endswith("_p") else v) for k, v in r.items() if not k.startswith("sum_w")}})
            recs.append((sg, r["re_log2_fc"], r["sum_w_re"], r["fe_log2_fc"], r["sum_w_fe"]))
        if len(recs) >= 2:
            df_b = len(recs) - 1
            w_re = np.array([x[2] for x in recs])
            y_re = np.array([x[1] for x in recs])
            qb_re = float(np.sum(w_re * (y_re - np.sum(w_re * y_re) / np.sum(w_re)) ** 2))
            pb_re = float(stats.chi2.sf(qb_re, df=df_b))

            w_fe = np.array([x[4] for x in recs])
            y_fe = np.array([x[3] for x in recs])
            qb_fe = float(np.sum(w_fe * (y_fe - np.sum(w_fe * y_fe) / np.sum(w_fe)) ** 2))
            pb_fe = float(stats.chi2.sf(qb_fe, df=df_b))

            flag = "SIGNIFICANT_RE_AND_FE" if (pb_re < args.alpha and pb_fe < args.alpha) else ("SIGNIFICANT_FE_ONLY_CHECK_TAU2" if pb_fe < args.alpha else ("SIGNIFICANT_RE_ONLY" if pb_re < args.alpha else "NOT_SIGNIFICANT"))
            q_rows.append({"stratum": stratum, "subgroups": " vs ".join(x[0] for x in recs), "q_between_re": round(qb_re, 4), "p_between_re": pb_re, "q_between_fe": round(qb_fe, 4), "p_between_fe": pb_fe, "q_between_flag": flag})

    args.out_dir.mkdir(parents=True, exist_ok=True)
    sg_df = pd.DataFrame(sg_rows)
    q_df = pd.DataFrame(q_rows)
    sg_df.to_csv(args.out_dir / "ereg_subgroup_re_vs_fe_meta.csv", index=False)
    q_df.to_csv(args.out_dir / "ereg_subgroup_q_tests_re_vs_fe.csv", index=False)

if __name__ == "__main__":
    main()
