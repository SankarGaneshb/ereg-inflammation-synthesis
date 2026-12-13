from __future__ import annotations

import argparse
import importlib.util
from pathlib import Path
import sys

import numpy as np
import pandas as pd
from scipy import stats

sys.path.insert(0, str(Path(__file__).resolve().parent))
from ereg_common import pool_meta_effects, write_run_manifest  # noqa: E402


def _load_05_module():
    path = Path(__file__).resolve().parent / "05_scanpy_ereg_pseudobulk.py"
    spec = importlib.util.spec_from_file_location("pb_mod", path)
    mod = importlib.util.module_from_spec(spec)
    assert spec and spec.loader
    spec.loader.exec_module(mod)
    return mod


def main() -> None:
    parser = argparse.ArgumentParser(
        description="Subgroup heterogeneity Q_between tests (RE vs FE) on donor-aware NB GLM log2FC."
    )
    parser.add_argument("--h5ad", nargs="+", type=Path, required=True)
    parser.add_argument("--subgroup-map", nargs="+", required=True)
    parser.add_argument("--donor-col", type=str, default=None)
    parser.add_argument("--condition-col", type=str, default=None)
    parser.add_argument("--celltype-col", type=str, default=None)
    parser.add_argument("--cond-1", type=str, default=None)
    parser.add_argument("--cond-2", type=str, default=None)
    parser.add_argument("--design", choices=["unpaired", "paired"], default="unpaired")
    parser.add_argument("--pair-col", type=str, default=None)
    parser.add_argument("--min-donors", type=int, default=3)
    parser.add_argument("--no-raw", action="store_true")
    parser.add_argument("--allow-non-integer", action="store_true")
    parser.add_argument("--estimator", choices=["reml-hk", "dl"], default="reml-hk")
    parser.add_argument("--out-dir", type=Path, default=Path("outputs/tables"))
    args = parser.parse_args()

    args.out_dir.mkdir(parents=True, exist_ok=True)
    sg_map = {k.strip(): v.strip() for item in args.subgroup_map if "=" in item for k, v in [item.split("=", 1)]}
    pb_mod = _load_05_module()
    effects = []

    for p in args.h5ad:
        if not p.exists():
            continue
        _, cdf = pb_mod.compute_dataset_pseudobulk_de(
            h5ad_path=p,
            donor_col=args.donor_col,
            condition_col=args.condition_col,
            celltype_col=args.celltype_col,
            cond_1=args.cond_1,
            cond_2=args.cond_2,
            design=args.design,
            pair_col=args.pair_col,
            min_donors=args.min_donors,
            use_raw=not args.no_raw,
            require_raw_counts=not args.allow_non_integer,
        )
        if cdf.empty:
            continue
        sg = sg_map.get(p.name, "Unassigned")
        valid = cdf[cdf["log2_fc"].notna() & cdf["se_log2_fc"].notna()]
        for _, r in valid.iterrows():
            effects.append({
                "h5ad_file": r["h5ad_file"],
                "subgroup": sg,
                "stratum": r["stratum"],
                "log2_fc": float(r["log2_fc"]),
                "se_log2_fc": float(r["se_log2_fc"]),
            })

    edf = pd.DataFrame(effects)
    if edf.empty:
        raise RuntimeError("No valid subgroup cohort strata met --min-donors and NB GLM convergence criteria.")

    sub_rows, q_rows = [], []
    for strat, sgrp in edf.groupby("stratum", sort=False):
        re_list = []
        fe_list = []
        for sg, g in sgrp.groupby("subgroup", sort=False):
            yi = g["log2_fc"].to_numpy(dtype=float)
            sei = g["se_log2_fc"].to_numpy(dtype=float)
            re_res = pool_meta_effects(yi, sei, estimator=args.estimator)
            vi = np.maximum(sei ** 2, 1e-8)
            wi = 1.0 / vi
            sw_fe = float(np.sum(wi))
            y_fe = float(np.sum(wi * yi) / sw_fe)
            se_fe = float(np.sqrt(1.0 / sw_fe))
            sub_rows.append({
                "stratum": str(strat),
                "subgroup": str(sg),
                "k_datasets": int(re_res["k_datasets"]),
                "estimator": args.estimator,
                "re_log2_fc": round(float(re_res["pooled_log2_fc"]), 4),
                "re_se": round(float(re_res["se_pooled"]), 4),
                "re_p": float(re_res["p_value"]),
                "fe_log2_fc": round(y_fe, 4),
                "fe_se": round(se_fe, 4),
                "fe_p": float(2.0 * stats.norm.sf(abs(y_fe / se_fe))),
                "i2_pct": round(float(re_res["i2_pct"]), 2) if pd.notna(re_res["i2_pct"]) else np.nan,
                "small_k_warning": re_res["small_k_warning"],
            })
            if np.isfinite(re_res["pooled_log2_fc"]) and np.isfinite(re_res["se_pooled"]) and re_res["se_pooled"] > 0:
                re_list.append((float(re_res["pooled_log2_fc"]), 1.0 / max(float(re_res["se_pooled"]) ** 2, 1e-8)))
            fe_list.append((y_fe, sw_fe))

        if len(re_list) >= 2:
            df_b = len(re_list) - 1
            tot_wre = sum(w for _, w in re_list)
            ov_re = sum(w * y for y, w in re_list) / tot_wre
            qb_re = sum(w * (y - ov_re) ** 2 for y, w in re_list)

            tot_wfe = sum(w for _, w in fe_list)
            ov_fe = sum(w * y for y, w in fe_list) / tot_wfe
            qb_fe = sum(w * (y - ov_fe) ** 2 for y, w in fe_list)

            p_re = float(stats.chi2.sf(qb_re, df=df_b))
            p_fe = float(stats.chi2.sf(qb_fe, df=df_b))
            q_rows.append({
                "stratum": str(strat),
                "subgroups": " vs ".join(sorted(sgrp["subgroup"].unique())),
                "q_between_re": round(qb_re, 4),
                "p_between_re": p_re,
                "q_between_fe": round(qb_fe, 4),
                "p_between_fe": p_fe,
                "q_between_flag": "SIGNIFICANT_SUBGROUP_HETEROGENEITY" if p_re < 0.05 else "NOT_SIGNIFICANT",
            })

    pd.DataFrame(sub_rows).to_csv(args.out_dir / "ereg_subgroup_re_vs_fe_meta.csv", index=False)
    pd.DataFrame(q_rows).to_csv(args.out_dir / "ereg_subgroup_q_tests_re_vs_fe.csv", index=False)
    write_run_manifest(args.out_dir, Path(__file__).name, vars(args), args.h5ad)


if __name__ == "__main__":
    main()
