from __future__ import annotations

import argparse
from pathlib import Path
import sys

import numpy as np
import pandas as pd
import scanpy as sc

sys.path.insert(0, str(Path(__file__).resolve().parent))
from ereg_common import (  # noqa: E402
    DEFAULT_CELLTYPE_COLS,
    DEFAULT_CONDITION_COLS,
    EREG_ALIASES,
    resolve_column,
    resolve_gene_vector,
    write_run_manifest,
)


def summarize_group(arr: np.ndarray) -> dict[str, float | int]:
    q25, q75 = np.percentile(arr, [25, 75]) if len(arr) > 0 else (np.nan, np.nan)
    return {
        "n_cells": int(len(arr)),
        "n_ereg_pos": int(np.sum(arr > 0)),
        "pct_ereg_pos": round(float(np.mean(arr > 0) * 100.0), 2) if len(arr) > 0 else 0.0,
        "mean": round(float(np.mean(arr)), 4) if len(arr) > 0 else np.nan,
        "sd": round(float(np.std(arr, ddof=1)), 4) if len(arr) > 1 else 0.0,
        "median": round(float(np.median(arr)), 4) if len(arr) > 0 else np.nan,
        "iqr": round(float(q75 - q25), 4) if len(arr) > 0 else np.nan,
    }


def main() -> None:
    parser = argparse.ArgumentParser(
        description="Compute descriptive-only cell-level EREG summaries (no cell-level inferential p-values)."
    )
    parser.add_argument("--h5ad", nargs="+", type=Path, required=True)
    parser.add_argument("--celltype-col", type=str, default=None)
    parser.add_argument("--condition-col", type=str, default=None)
    parser.add_argument("--min-cells", type=int, default=3)
    parser.add_argument("--no-raw", action="store_true")
    parser.add_argument("--out-dir", type=Path, default=Path("outputs/tables"))
    args = parser.parse_args()

    args.out_dir.mkdir(parents=True, exist_ok=True)
    ct_all: list[pd.DataFrame] = []
    cond_all: list[pd.DataFrame] = []

    for p in args.h5ad:
        if not p.exists():
            continue
        adata = sc.read_h5ad(p)
        ct_col = resolve_column(adata.obs, args.celltype_col, DEFAULT_CELLTYPE_COLS, "celltype")
        expr, matched_gene, expr_src, _ = resolve_gene_vector(
            adata, EREG_ALIASES, "EREG", use_raw=not args.no_raw, require_raw_counts=False
        )
        df = pd.DataFrame({"cell_type": adata.obs[ct_col].astype(str).values, "ereg": expr})

        for ct, g in df.groupby("cell_type", sort=False):
            if len(g) >= args.min_cells:
                row = {
                    "h5ad_file": p.name,
                    "matched_gene": matched_gene,
                    "expr_source": expr_src,
                    "cell_type": str(ct),
                    "inference_note": "DESCRIPTIVE_ONLY_NOT_DONOR_INFERENTIAL",
                }
                row.update(summarize_group(g["ereg"].to_numpy(dtype=float)))
                ct_all.append(pd.DataFrame([row]))

        c_col = next((c for c in ([args.condition_col] if args.condition_col else DEFAULT_CONDITION_COLS) if c in adata.obs.columns), None)
        if c_col:
            df["condition"] = adata.obs[c_col].astype(str).values
            for strat, sub in [("ALL_CELLS", df)] + list(df.groupby("cell_type", sort=False)):
                for cond, c_grp in sub.groupby("condition", sort=False):
                    if len(c_grp) >= args.min_cells:
                        row = {
                            "h5ad_file": p.name,
                            "stratum": str(strat),
                            "condition": str(cond),
                            "inference_note": "DESCRIPTIVE_ONLY_NOT_DONOR_INFERENTIAL",
                        }
                        row.update(summarize_group(c_grp["ereg"].to_numpy(dtype=float)))
                        cond_all.append(pd.DataFrame([row]))

    if ct_all:
        pd.concat(ct_all, ignore_index=True).to_csv(args.out_dir / "ereg_celltype_descriptive_summary.csv", index=False)
    if cond_all:
        pd.concat(cond_all, ignore_index=True).to_csv(args.out_dir / "ereg_condition_descriptive_summary.csv", index=False)

    write_run_manifest(
        args.out_dir,
        script_name=Path(__file__).name,
        params=vars(args),
        input_paths=args.h5ad,
    )


if __name__ == "__main__":
    main()
