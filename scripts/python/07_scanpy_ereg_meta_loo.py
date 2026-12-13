from __future__ import annotations

import argparse
from pathlib import Path
import sys

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parent))
from ereg_common import pool_meta_effects, write_run_manifest  # noqa: E402


def main() -> None:
    parser = argparse.ArgumentParser(
        description="Leave-one-out sensitivity analysis using the declared meta-analysis estimator."
    )
    parser.add_argument("--effects-csv", type=Path, required=True)
    parser.add_argument("--estimator", choices=["reml-hk", "dl"], default="reml-hk")
    parser.add_argument("--out-dir", type=Path, default=Path("outputs/tables"))
    args = parser.parse_args()

    args.out_dir.mkdir(parents=True, exist_ok=True)
    edf = pd.read_csv(args.effects_csv)
    rows = []
    for s, grp in edf.groupby("stratum", sort=False):
        if len(grp) < 2:
            continue
        grp = grp.reset_index(drop=True)
        full = pool_meta_effects(
            grp["log2_fc"].to_numpy(dtype=float),
            grp["se_log2_fc"].to_numpy(dtype=float),
            estimator=args.estimator,
        )
        for i in range(len(grp)):
            sub = grp.drop(index=i)
            loo = pool_meta_effects(
                sub["log2_fc"].to_numpy(dtype=float),
                sub["se_log2_fc"].to_numpy(dtype=float),
                estimator=args.estimator,
            )
            rows.append({
                "stratum": str(s),
                "estimator": args.estimator,
                "omitted_h5ad": grp.loc[i, "h5ad_file"],
                "k_remaining": int(loo["k_datasets"]),
                "full_pooled_log2_fc": round(float(full["pooled_log2_fc"]), 4),
                "loo_log2_fc": round(float(loo["pooled_log2_fc"]), 4),
                "loo_ci_low": round(float(loo["ci_low"]), 4),
                "loo_ci_high": round(float(loo["ci_high"]), 4),
                "delta_vs_full_log2_fc": round(float(loo["pooled_log2_fc"] - full["pooled_log2_fc"]), 4),
                "full_i2_pct": round(float(full["i2_pct"]), 2) if pd.notna(full["i2_pct"]) else np.nan,
                "loo_i2_pct": round(float(loo["i2_pct"]), 2) if pd.notna(loo["i2_pct"]) else np.nan,
                "loo_p_value": float(loo["p_value"]),
                "direction_preserved": bool(np.sign(loo["pooled_log2_fc"]) == np.sign(full["pooled_log2_fc"])),
            })

    if not rows:
        raise RuntimeError("No stratum has >= 2 cohorts for LOO sensitivity.")
    out_df = pd.DataFrame(rows)
    out_df.to_csv(args.out_dir / "ereg_leave_one_out_sensitivity.csv", index=False)

    sub = out_df[out_df["stratum"] == "ALL_CELLS"].iloc[::-1].reset_index(drop=True)
    if not sub.empty:
        fig, ax = plt.subplots(figsize=(9, max(3.5, 0.65 * len(sub) + 1.8)))
        y = np.arange(len(sub))
        for yi, (_, r) in zip(y, sub.iterrows()):
            ax.errorbar(r["loo_log2_fc"], yi, xerr=[[r["loo_log2_fc"] - r["loo_ci_low"]], [r["loo_ci_high"] - r["loo_log2_fc"]]], fmt="o", color="#1565C0", ecolor="#37474F", capsize=4)
        ax.axvline(float(sub["full_pooled_log2_fc"].iloc[0]), color="#C62828", linestyle="--", label="Full Pooled")
        ax.axvline(0.0, color="#607D8B", linestyle=":")
        ax.set_yticks(y)
        ax.set_yticklabels([f"Omit {r['omitted_h5ad']}" for _, r in sub.iterrows()])
        ax.set_xlabel(f"LOO Pooled Log2FC ({args.estimator.upper()}, 95% CI)")
        ax.set_title("Leave-One-Out Sensitivity (ALL_CELLS)")
        ax.legend()
        plt.tight_layout()
        plt.savefig(args.out_dir / "ereg_loo_sensitivity.png", dpi=300, bbox_inches="tight")
        plt.close(fig)

    write_run_manifest(args.out_dir, Path(__file__).name, vars(args), [args.effects_csv])


if __name__ == "__main__":
    main()
