from __future__ import annotations

import argparse
from pathlib import Path
import importlib.util
import sys

import matplotlib.pyplot as plt
from matplotlib.patches import Polygon
import numpy as np
import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parent))
from ereg_common import benjamini_hochberg, pool_meta_effects, write_run_manifest  # noqa: E402


def _load_05_module():
    path = Path(__file__).resolve().parent / "05_scanpy_ereg_pseudobulk.py"
    spec = importlib.util.spec_from_file_location("pb_mod", path)
    mod = importlib.util.module_from_spec(spec)
    assert spec and spec.loader
    spec.loader.exec_module(mod)
    return mod


def main() -> None:
    parser = argparse.ArgumentParser(
        description="Random-effects meta-analysis of donor-aware NB GLM EREG log2FC across cohorts."
    )
    parser.add_argument("--h5ad", nargs="+", type=Path, required=True)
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
    pb_mod = _load_05_module()
    effects: list[dict] = []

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
        valid = cdf[cdf["log2_fc"].notna() & cdf["se_log2_fc"].notna()]
        for _, r in valid.iterrows():
            effects.append({
                "h5ad_file": r["h5ad_file"],
                "stratum": r["stratum"],
                "estimand": "log2_fc_nb_glm",
                "n_donors_1": int(r["n_donors_1"]),
                "n_donors_2": int(r["n_donors_2"]),
                "log2_fc": float(r["log2_fc"]),
                "se_log2_fc": float(r["se_log2_fc"]),
                "ci_low": float(r["ci_low"]),
                "ci_high": float(r["ci_high"]),
                "status": r["status"],
            })

    if not effects:
        raise RuntimeError("No valid cohort strata met --min-donors and NB GLM convergence criteria.")

    edf = pd.DataFrame(effects)
    edf.to_csv(args.out_dir / "ereg_dataset_effects.csv", index=False)

    meta_rows = []
    for s, grp in edf.groupby("stratum", sort=False):
        pooled = pool_meta_effects(
            grp["log2_fc"].to_numpy(dtype=float),
            grp["se_log2_fc"].to_numpy(dtype=float),
            estimator=args.estimator,
        )
        meta_rows.append({"stratum": str(s), "estimand": "log2_fc_nb_glm", **pooled})

    mdf = pd.DataFrame(meta_rows)
    valid_p = mdf["p_value"].notna()
    mdf["fdr_bh"] = np.nan
    if valid_p.any():
        mdf.loc[valid_p, "fdr_bh"] = benjamini_hochberg(mdf.loc[valid_p, "p_value"].to_numpy(dtype=float))
    mdf.to_csv(args.out_dir / "ereg_re_meta_analysis.csv", index=False)

    sub_e = edf[edf["stratum"] == "ALL_CELLS"].reset_index(drop=True)
    sub_m_df = mdf[mdf["stratum"] == "ALL_CELLS"]
    if not sub_e.empty and not sub_m_df.empty:
        sub_m = sub_m_df.iloc[0]
        fig, ax = plt.subplots(figsize=(9.5, max(3.5, 0.7 * len(sub_e) + 2.2)))
        y = np.arange(len(sub_e))[::-1] + 1.2
        for yi, (_, r) in zip(y, sub_e.iterrows()):
            ax.errorbar(r["log2_fc"], yi, xerr=[[r["log2_fc"] - r["ci_low"]], [r["ci_high"] - r["log2_fc"]]], fmt="s", color="#1565C0", ecolor="#37474F", capsize=4)
        pm, lo, hi = float(sub_m["pooled_log2_fc"]), float(sub_m["ci_low"]), float(sub_m["ci_high"])
        if np.isfinite(pm) and np.isfinite(lo) and np.isfinite(hi):
            ax.add_patch(Polygon([(lo, 0.2), (pm, 0.45), (hi, 0.2), (pm, -0.05)], closed=True, facecolor="#C62828", edgecolor="#7F0000"))
        ax.axvline(0.0, color="#455A64", linestyle="--")
        ax.set_yticks(list(y) + [0.2])
        ax.set_yticklabels([f"{r['h5ad_file']} ({r['n_donors_1']}v{r['n_donors_2']})" for _, r in sub_e.iterrows()] + [f"Pooled ({args.estimator.upper()})"])
        ax.set_xlabel("NB GLM Log2 Fold Change (95% CI)")
        i2_txt = f"{sub_m['i2_pct']:.1f}%" if pd.notna(sub_m["i2_pct"]) else "NA"
        ax.set_title(f"EREG Forest Plot (ALL_CELLS) | I^2={i2_txt}, p={sub_m['p_value']:.3g}")
        plt.tight_layout()
        plt.savefig(args.out_dir / "ereg_re_meta_forest.png", dpi=300, bbox_inches="tight")
        plt.close(fig)

    write_run_manifest(args.out_dir, Path(__file__).name, vars(args), args.h5ad)


if __name__ == "__main__":
    main()
