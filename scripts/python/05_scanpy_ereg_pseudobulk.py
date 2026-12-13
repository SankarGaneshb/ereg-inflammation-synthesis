from __future__ import annotations

import argparse
from pathlib import Path
import sys

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import scanpy as sc

sys.path.insert(0, str(Path(__file__).resolve().parent))
from ereg_common import (  # noqa: E402
    DEFAULT_CELLTYPE_COLS,
    DEFAULT_CONDITION_COLS,
    DEFAULT_DONOR_COLS,
    EREG_ALIASES,
    benjamini_hochberg,
    fit_pseudobulk_nb_glm,
    resolve_column,
    resolve_gene_vector,
    write_run_manifest,
)


def compute_dataset_pseudobulk_de(
    h5ad_path: Path,
    donor_col: str | None = None,
    condition_col: str | None = None,
    celltype_col: str | None = None,
    cond_1: str | None = None,
    cond_2: str | None = None,
    design: str = "unpaired",
    pair_col: str | None = None,
    min_donors: int = 3,
    use_raw: bool = True,
    require_raw_counts: bool = True,
) -> tuple[pd.DataFrame, pd.DataFrame]:
    """Aggregate raw counts to donor pseudobulk and fit Negative Binomial GLM per stratum."""
    adata = sc.read_h5ad(h5ad_path)
    d_col = resolve_column(adata.obs, donor_col, DEFAULT_DONOR_COLS, "donor")
    c_col = resolve_column(adata.obs, condition_col, DEFAULT_CONDITION_COLS, "condition")
    ct_col = resolve_column(adata.obs, celltype_col, DEFAULT_CELLTYPE_COLS, "celltype")
    expr, matched_gene, expr_src, lib_sizes = resolve_gene_vector(
        adata,
        EREG_ALIASES,
        "EREG",
        use_raw=use_raw,
        require_raw_counts=require_raw_counts,
    )

    df = pd.DataFrame(
        {
            "donor_id": adata.obs[d_col].astype(str).values,
            "condition": adata.obs[c_col].astype(str).values,
            "cell_type": adata.obs[ct_col].astype(str).values,
            "ereg_counts": expr,
            "library_size": lib_sizes,
        }
    )
    if design == "paired":
        p_col = pair_col or d_col
        if p_col not in adata.obs.columns:
            raise KeyError(f"pair-col '{p_col}' not found in adata.obs.")
        df["pair_id"] = adata.obs[p_col].astype(str).values
    else:
        df["pair_id"] = df["donor_id"]

    present = [c for c in df["condition"].dropna().unique() if str(c).strip() != ""]
    if bool(cond_1) != bool(cond_2):
        raise ValueError("Pass both --cond-1 and --cond-2 together, or omit both for auto-detection.")
    if cond_1 and cond_2:
        c1, c2 = cond_1, cond_2
    elif len(present) >= 2:
        c1, c2 = str(present[0]), str(present[1])
    else:
        return pd.DataFrame(), pd.DataFrame()

    sub = df[df["condition"].isin([c1, c2])].copy()

    pb_all = (
        sub.groupby(["donor_id", "condition", "pair_id"], as_index=False)
        .agg(gene_counts=("ereg_counts", "sum"), library_size=("library_size", "sum"), n_cells=("ereg_counts", "count"))
    )
    pb_all["stratum"] = "ALL_CELLS"

    pb_ct = (
        sub.groupby(["cell_type", "donor_id", "condition", "pair_id"], as_index=False)
        .agg(gene_counts=("ereg_counts", "sum"), library_size=("library_size", "sum"), n_cells=("ereg_counts", "count"))
    )
    pb_ct["stratum"] = pb_ct["cell_type"]

    pb = pd.concat([pb_all, pb_ct.drop(columns=["cell_type"])], ignore_index=True)
    pb.insert(0, "h5ad_file", h5ad_path.name)
    pb["matched_gene"] = matched_gene
    pb["expr_source"] = expr_src
    pb["cpm"] = np.where(pb["library_size"] > 0, (pb["gene_counts"] / pb["library_size"]) * 1e4, 0.0)

    comp_rows = []
    for stratum, grp in pb.groupby("stratum", sort=False):
        fit = fit_pseudobulk_nb_glm(grp, cond_1=c1, cond_2=c2, design=design, min_donors=min_donors)
        comp_rows.append(
            {
                "h5ad_file": h5ad_path.name,
                "stratum": str(stratum),
                "condition_1": c1,
                "condition_2": c2,
                **fit,
            }
        )

    cdf = pd.DataFrame(comp_rows)
    if not cdf.empty:
        valid_mask = cdf["raw_p_value"].notna()
        cdf["fdr_bh"] = np.nan
        if valid_mask.any():
            cdf.loc[valid_mask, "fdr_bh"] = benjamini_hochberg(cdf.loc[valid_mask, "raw_p_value"].to_numpy(dtype=float))
        cdf["neg_log10_fdr"] = np.where(
            cdf["fdr_bh"].notna(),
            np.round(-np.log10(np.clip(cdf["fdr_bh"].fillna(1.0).to_numpy(), 1e-300, 1.0)), 4),
            np.nan,
        )
        cdf["family_of_tests"] = f"{h5ad_path.name}:ALL_VALID_STRATA_BH(n={int(valid_mask.sum())})"
    return pb, cdf


def main() -> None:
    parser = argparse.ArgumentParser(
        description="Donor-aware count-based Negative Binomial GLM pseudobulk differential expression for EREG."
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
    parser.add_argument("--allow-non-integer", action="store_true", help="Allow non-integer inputs (not recommended).")
    parser.add_argument("--out-dir", type=Path, default=Path("outputs/tables"))
    args = parser.parse_args()

    args.out_dir.mkdir(parents=True, exist_ok=True)
    all_pb: list[pd.DataFrame] = []
    all_comp: list[pd.DataFrame] = []

    for p in args.h5ad:
        if not p.exists():
            continue
        pb, cdf = compute_dataset_pseudobulk_de(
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
        if not pb.empty:
            all_pb.append(pb)
        if not cdf.empty:
            all_comp.append(cdf)

    if all_pb:
        pd.concat(all_pb, ignore_index=True).to_csv(args.out_dir / "ereg_donor_pseudobulk_values.csv", index=False)
    if all_comp:
        comp_df = pd.concat(all_comp, ignore_index=True)
        comp_df.to_csv(args.out_dir / "ereg_pseudobulk_condition_comparisons.csv", index=False)

        plot_df = comp_df[comp_df["log2_fc"].notna()].iloc[::-1].reset_index(drop=True)
        if not plot_df.empty:
            fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(13, max(4.2, 0.55 * len(plot_df) + 1.8)), sharey=True)
            y = np.arange(len(plot_df))
            ax1.barh(y, plot_df["log2_fc"], color=["#C62828" if x >= 0 else "#1565C0" for x in plot_df["log2_fc"]])
            ax1.axvline(0.0, color="#37474F", linestyle="--")
            ax1.set_yticks(y)
            ax1.set_yticklabels([f"{r['h5ad_file']} | {r['stratum']}" for _, r in plot_df.iterrows()])
            ax1.set_xlabel("NB GLM Log2 Fold Change (Cond 1 / Cond 2)")
            ax1.set_title("A. Donor Pseudobulk NB GLM Log2FC")
            ax2.barh(
                y,
                plot_df["neg_log10_fdr"].fillna(0.0),
                color=["#2E7D32" if q < 0.05 else "#90A4AE" for q in plot_df["fdr_bh"].fillna(1.0)],
            )
            ax2.axvline(-np.log10(0.05), color="#D84315", linestyle="--")
            ax2.set_xlabel("-log10(BH FDR)")
            ax2.set_title("B. Donor-Aware Statistical Significance")
            plt.tight_layout()
            plt.savefig(args.out_dir / "ereg_pseudobulk_fc_fdr.png", dpi=300, bbox_inches="tight")
            plt.close(fig)

    write_run_manifest(
        args.out_dir,
        script_name=Path(__file__).name,
        params=vars(args),
        input_paths=args.h5ad,
    )


if __name__ == "__main__":
    main()
