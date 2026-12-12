from __future__ import annotations

import argparse
from pathlib import Path
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from scipy import stats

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
    parser = argparse.ArgumentParser(description="Run Leave-One-Dataset-Out sensitivity on ereg_dataset_effects.csv.")
    parser.add_argument("--effects-csv", type=Path, default=Path("outputs/tables/ereg_dataset_effects.csv"))
    parser.add_argument("--out-dir", type=Path, default=Path("outputs/tables"))
    args = parser.parse_args()

    eff_df = pd.read_csv(args.effects_csv)
    loo_rows = []
    for stratum, grp in eff_df.groupby("stratum", sort=False):
        g = grp.reset_index(drop=True)
        if len(g) < 2:
            continue
        full = dersimonian_laird_pool(g["log2_fc"].to_numpy(), g["se_log2_fc"].to_numpy())
        for i in range(len(g)):
            sub = g.drop(index=i)
            r = dersimonian_laird_pool(sub["log2_fc"].to_numpy(), sub["se_log2_fc"].to_numpy())
            loo_rows.append({
                "stratum": stratum,
                "omitted_h5ad": g.loc[i, "h5ad_file"],
                "k_remaining": int(r["k_datasets"]),
                "full_pooled_log2_fc": round(full["pooled_log2_fc"], 4),
                "loo_log2_fc": round(r["pooled_log2_fc"], 4),
                "loo_ci_low": round(r["ci_low"], 4),
                "loo_ci_high": round(r["ci_high"], 4),
                "delta_vs_full_log2_fc": round(r["pooled_log2_fc"] - full["pooled_log2_fc"], 4),
                "full_i2_pct": round(full["i2_pct"], 2),
                "loo_i2_pct": round(r["i2_pct"], 2),
                "delta_i2_pct": round(r["i2_pct"] - full["i2_pct"], 2),
                "loo_p_value": float(r["p_value"]),
                "direction_preserved": bool(np.sign(r["pooled_log2_fc"]) == np.sign(full["pooled_log2_fc"])),
            })

    if loo_rows:
        loo_df = pd.DataFrame(loo_rows)
        args.out_dir.mkdir(parents=True, exist_ok=True)
        loo_df.to_csv(args.out_dir / "ereg_leave_one_out_sensitivity.csv", index=False)
        plot_df = loo_df.iloc[::-1].reset_index(drop=True)
        fig, ax = plt.subplots(figsize=(10, max(4.0, 0.45 * len(plot_df) + 1.5)))
        ax.axvline(0.0, color="#37474F", linestyle="--")
        for idx, r in plot_df.iterrows():
            ax.plot([r["loo_ci_low"], r["loo_ci_high"]], [idx, idx], color="#546E7A")
            ax.plot(r["loo_log2_fc"], idx, marker="o", color="#2E7D32" if r["direction_preserved"] else "#C62828")
        ax.set_yticks(range(len(plot_df)))
        ax.set_yticklabels([f"{r['stratum']} | omit {r['omitted_h5ad']}" for _, r in plot_df.iterrows()], fontsize=8.5)
        ax.set_xlabel("Leave-One-Out Pooled log2FC (95% CI)")
        plt.tight_layout()
        plt.savefig(args.out_dir / "ereg_loo_sensitivity.png", dpi=300, bbox_inches="tight")
        plt.close(fig)

if __name__ == "__main__":
    main()
