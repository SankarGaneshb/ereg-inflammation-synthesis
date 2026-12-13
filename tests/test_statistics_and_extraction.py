from __future__ import annotations

import importlib.util
from pathlib import Path
import sys

import anndata as ad
import numpy as np
import pandas as pd
import pytest
import scipy.sparse as sp

PY_DIR = Path(__file__).resolve().parents[1] / "scripts" / "python"
sys.path.insert(0, str(PY_DIR))

from ereg_common import benjamini_hochberg, pool_meta_effects  # noqa: E402


def _load_mod(filename: str):
    spec = importlib.util.spec_from_file_location(filename.replace(".py", ""), PY_DIR / filename)
    mod = importlib.util.module_from_spec(spec)
    assert spec and spec.loader
    spec.loader.exec_module(mod)
    return mod


def _make_synthetic_counts_h5ad(
    path: Path,
    cells_per_donor_case: int = 25,
    cells_per_donor_ctrl: int = 25,
    paired: bool = False,
    integer_counts: bool = True,
    seed: int = 42,
) -> Path:
    rng = np.random.default_rng(seed)
    genes = np.array(["EREG", "AREG", "IL6", "TNF", "EGFR"])
    obs_rows, expr_rows = [], []

    for c_idx, cond in enumerate(["Case", "Control"]):
        for d_idx in range(4):
            donor = f"P{d_idx}" if paired else f"D_{c_idx}_{d_idx}"
            n_cells = cells_per_donor_case if cond == "Case" else cells_per_donor_ctrl
            for _ in range(n_cells):
                lam_ereg = 4.0 if cond == "Case" else 1.0
                if integer_counts:
                    vec = np.array([
                        rng.poisson(lam_ereg),
                        rng.poisson(2.0),
                        rng.poisson(5.0),
                        rng.poisson(5.0),
                        rng.poisson(4.0),
                    ], dtype=float)
                else:
                    vec = np.array([lam_ereg + 0.35, 2.1, 5.2, 4.9, 4.1], dtype=float)
                obs_rows.append({
                    "donor_id": donor,
                    "pair_id": f"P{d_idx}",
                    "condition": cond,
                    "cell_type": "Fibroblasts",
                })
                expr_rows.append(vec)

    obs_df = pd.DataFrame(obs_rows, index=[f"c_{i}" for i in range(len(obs_rows))])
    var_df = pd.DataFrame(index=genes)
    adata = ad.AnnData(X=sp.csr_matrix(np.vstack(expr_rows)), obs=obs_df, var=var_df)
    adata.write_h5ad(path)
    return path


def test_bh_fdr_monotonic_on_unsorted_pvalues() -> None:
    p = np.array([0.80, 0.01, 0.20, 0.04, np.nan])
    q = benjamini_hochberg(p)
    assert np.isnan(q[4])
    valid_p = p[:4]
    valid_q = q[:4]
    assert np.all(valid_q >= valid_p - 1e-12)
    np.testing.assert_allclose(valid_q, [0.80, 0.04, 0.26666667, 0.08], atol=1e-6)


def test_pseudobulk_cell_inflation_does_not_inflate_donors_or_shrink_se(tmp_path: Path) -> None:
    pb_mod = _load_mod("05_scanpy_ereg_pseudobulk.py")
    h_small = _make_synthetic_counts_h5ad(tmp_path / "small.h5ad", cells_per_donor_case=20, cells_per_donor_ctrl=20, seed=7)
    h_large = _make_synthetic_counts_h5ad(tmp_path / "large.h5ad", cells_per_donor_case=400, cells_per_donor_ctrl=20, seed=7)

    _, res_small = pb_mod.compute_dataset_pseudobulk_de(h_small, cond_1="Case", cond_2="Control", min_donors=3)
    _, res_large = pb_mod.compute_dataset_pseudobulk_de(h_large, cond_1="Case", cond_2="Control", min_donors=3)

    row_s = res_small[res_small["stratum"] == "ALL_CELLS"].iloc[0]
    row_l = res_large[res_large["stratum"] == "ALL_CELLS"].iloc[0]
    assert row_s["n_donors_1"] == 4 and row_l["n_donors_1"] == 4
    assert row_s["log2_fc"] > 1.0 and row_l["log2_fc"] > 1.0
    # SE is governed by donor count (4 vs 4), not cell count (1600 vs 80)
    assert row_l["se_log2_fc"] >= 0.5 * row_s["se_log2_fc"]


def test_pseudobulk_rejects_non_integer_and_detects_repeated_unpaired(tmp_path: Path) -> None:
    pb_mod = _load_mod("05_scanpy_ereg_pseudobulk.py")
    h_float = _make_synthetic_counts_h5ad(tmp_path / "float.h5ad", integer_counts=False)
    with pytest.raises(ValueError, match="non-negative integer counts"):
        pb_mod.compute_dataset_pseudobulk_de(h_float, cond_1="Case", cond_2="Control")

    h_paired = _make_synthetic_counts_h5ad(tmp_path / "paired.h5ad", paired=True)
    with pytest.raises(ValueError, match="Duplicate donor_id"):
        pb_mod.compute_dataset_pseudobulk_de(h_paired, cond_1="Case", cond_2="Control", design="unpaired")

    _, res_paired = pb_mod.compute_dataset_pseudobulk_de(
        h_paired, cond_1="Case", cond_2="Control", design="paired", pair_col="pair_id", min_donors=3
    )
    row_p = res_paired[res_paired["stratum"] == "ALL_CELLS"].iloc[0]
    assert row_p["status"] == "OK"
    assert row_p["log2_fc"] > 1.0


def test_structured_extraction_rejects_ambiguous_and_mixed_units() -> None:
    ex_mod = _load_mod("02_analyze_ereg_synthesis.py")
    df = pd.DataFrame([
        {
            "Study_ID": "Valid_Mean", "Disease_Model": "RA",
            "Arm1_Group": "RA", "Arm1_N": 40, "Arm1_Stat_Type": "Mean_SD", "Arm1_Estimate": "150.0", "Arm1_Dispersion": "30.0",
            "Arm2_Group": "HC", "Arm2_N": 30, "Arm2_Stat_Type": "Mean_SD", "Arm2_Estimate": "50.0", "Arm2_Dispersion": "10.0",
            "Unit": "pg/mL", "Source_Locator": "Table 1", "Source_Quantitative_Quote": "150 vs 50",
        },
        {
            "Study_ID": "Bad_Prose", "Disease_Model": "RA",
            "Arm1_Group": "RA", "Arm1_N": 40, "Arm1_Stat_Type": "Mean_SD", "Arm1_Estimate": "82-240", "Arm1_Dispersion": "30.0",
            "Arm2_Group": "HC", "Arm2_N": 30, "Arm2_Stat_Type": "Mean_SD", "Arm2_Estimate": "50.0", "Arm2_Dispersion": "10.0",
            "Unit": "pg/mL", "Source_Locator": "Table 2", "Source_Quantitative_Quote": "82-240",
        },
        {
            "Study_ID": "Missing_Loc", "Disease_Model": "PsO",
            "Arm1_Group": "PsO", "Arm1_N": 20, "Arm1_Stat_Type": "Log2FC", "Arm1_Estimate": "2.5", "Arm1_Dispersion": "0.4",
            "Arm2_Group": "Ctrl", "Arm2_N": 20, "Arm2_Stat_Type": "Log2FC", "Arm2_Estimate": "0.0", "Arm2_Dispersion": "0.2",
            "Unit": "Log2FC", "Source_Locator": "NR", "Source_Quantitative_Quote": "Log2FC 2.5",
        },
    ])
    valid, quarantined = ex_mod.validate_and_compute_structured_metrics(df)
    assert list(valid["Study_ID"]) == ["Valid_Mean"]
    assert valid.iloc[0]["Arm_Difference"] == pytest.approx(100.0)
    assert set(quarantined["Study_ID"]) == {"Bad_Prose", "Missing_Loc"}


def test_meta_analysis_reml_hk_and_dl_and_single_study_guard() -> None:
    yi = np.array([1.0, 1.5, 2.0])
    sei = np.array([0.2, 0.25, 0.3])
    dl = pool_meta_effects(yi, sei, estimator="dl")
    reml = pool_meta_effects(yi, sei, estimator="reml-hk")

    assert dl["k_datasets"] == 3
    assert reml["k_datasets"] == 3
    assert 1.2 < dl["pooled_log2_fc"] < 1.7
    assert 1.2 < reml["pooled_log2_fc"] < 1.7
    # HKSJ t-interval must be wider than DL normal interval for k=3
    assert (reml["ci_high"] - reml["ci_low"]) > (dl["ci_high"] - dl["ci_low"])
    assert reml["small_k_warning"] == "LOW_K_UNRELIABLE_HETEROGENEITY"

    single = pool_meta_effects(np.array([1.2]), np.array([0.3]), estimator="reml-hk")
    assert np.isnan(single["tau2"]) and np.isnan(single["i2_pct"])
    assert single["small_k_warning"] == "SINGLE_STUDY_ONLY"


def test_ai_research_assistant_provenance_gating_and_contradictions(tmp_path: Path) -> None:
    ai_mod = _load_mod("11_ai_research_assistant.py")
    df = pd.DataFrame([
        {
            "Study_ID": "S1", "Disease_Model": "RA", "Biospecimen_Type": "Serum",
            "Assay_Platform": "ELISA", "EREG_Direction": "Upregulated",
            "Mechanistic_Role_Claimed": "Not_Assessed",
            "Source_Locator": "Table 1", "Source_Quantitative_Quote": "RA > HC",
        },
        {
            "Study_ID": "S2", "Disease_Model": "RA", "Biospecimen_Type": "Serum",
            "Assay_Platform": "ELISA", "EREG_Direction": "Downregulated",
            "Mechanistic_Role_Claimed": "Not_Assessed",
            "Source_Locator": "NR", "Source_Quantitative_Quote": "RA < HC",
        },
    ])
    staged = ai_mod.stage_human_gated_extractions(df)
    assert not staged["human_approved"].any()
    assert staged.loc[0, "ai_review_status"] == "PENDING_HUMAN_APPROVAL"
    assert staged.loc[1, "ai_review_status"] == "BLOCKED_MISSING_CITATION_OR_QUOTE"

    contradictions = ai_mod.detect_contradictions(df)
    assert len(contradictions) == 1
    assert contradictions.iloc[0]["observed_directions"] == "Downregulated vs Upregulated"

    brief = ai_mod.build_research_brief(df, contradictions, "Test Q?", "mock", "v1")
    assert "Direct Observations (Citation-Linked)" in brief
    assert "Computational Predictions (Not Experimental Proof)" in brief
