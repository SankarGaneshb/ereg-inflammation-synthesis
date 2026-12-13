from __future__ import annotations

import hashlib
import json
import platform
import subprocess
import sys
from datetime import datetime, timezone
from importlib import metadata
from pathlib import Path
from typing import Any, Sequence

import numpy as np
import pandas as pd
import scanpy as sc
from scipy import optimize, stats
import statsmodels.api as sm


EREG_ALIASES: list[str] = [
    "EREG",
    "Ereg",
    "ENSG00000124882",
    "ENSMUSG00000029377",
    "Epiregulin",
    "epiregulin",
    "EPR",
]

AREG_ALIASES: list[str] = [
    "AREG",
    "Areg",
    "ENSG00000109321",
    "ENSMUSG00000029378",
    "Amphiregulin",
    "amphiregulin",
    "AR",
]

DEFAULT_CELLTYPE_COLS: list[str] = [
    "cell_type",
    "celltype",
    "cluster",
    "cell_cluster",
    "major_cell_type",
    "annot",
    "annotation",
    "leiden",
    "louvain",
]

DEFAULT_CONDITION_COLS: list[str] = [
    "condition",
    "disease",
    "disease_state",
    "tissue_state",
    "lesion_status",
    "group",
    "status",
]

DEFAULT_DONOR_COLS: list[str] = [
    "donor_id",
    "donor",
    "patient_id",
    "patient",
    "sample_id",
    "sample",
    "subject_id",
    "orig.ident",
]


def benjamini_hochberg(pvals: np.ndarray) -> np.ndarray:
    """Compute monotonic Benjamini-Hochberg FDR adjusted p-values (q >= p)."""
    p = np.asarray(pvals, dtype=float)
    q = np.full(p.shape, np.nan, dtype=float)
    valid = ~np.isnan(p)
    if not np.any(valid):
        return q
    pv = p[valid]
    m = len(pv)
    order = np.argsort(pv)
    raw_sorted = pv[order] * m / np.arange(1, m + 1, dtype=float)
    adj_sorted = np.minimum.accumulate(raw_sorted[::-1])[::-1]
    q_valid = np.empty(m, dtype=float)
    q_valid[order] = np.clip(adj_sorted, 0.0, 1.0)
    q[valid] = q_valid
    return q


def resolve_column(
    df: pd.DataFrame,
    preferred: str | None,
    fallbacks: Sequence[str],
    label: str,
) -> str:
    """Resolve an obs column by explicit name or fallback list."""
    if preferred:
        if preferred not in df.columns:
            raise KeyError(f"{label} column '{preferred}' not found. Available: {list(df.columns)}")
        return preferred
    for col in fallbacks:
        if col in df.columns:
            return col
    raise KeyError(f"Could not auto-detect {label} column. Available: {list(df.columns)}")


def _is_integer_counts(arr: np.ndarray, tol: float = 1e-6) -> bool:
    if arr.size == 0:
        return False
    if np.any(arr < 0) or not np.all(np.isfinite(arr)):
        return False
    return bool(np.all(np.abs(arr - np.round(arr)) <= tol))


def resolve_gene_vector(
    adata: sc.AnnData,
    aliases: Sequence[str],
    gene_label: str = "EREG",
    use_raw: bool = True,
    require_raw_counts: bool = False,
) -> tuple[np.ndarray, str, str, np.ndarray]:
    """Extract gene vector and per-cell library sizes from adata.raw (preferred) or adata.X."""
    alias_lower = {a.lower() for a in aliases}
    sources: list[tuple[str, sc.AnnData]] = []
    if use_raw and adata.raw is not None:
        sources.append(("adata.raw", adata.raw.to_adata()))
    sources.append(("adata.X", adata))

    for src_name, target in sources:
        matched_idx: int | None = None
        matched_name = ""
        for idx, vn in enumerate(target.var_names):
            if str(vn).lower() in alias_lower:
                matched_idx = idx
                matched_name = str(vn)
                break
        if matched_idx is None:
            for col in target.var.columns:
                for pos, gv in enumerate(target.var[col].astype(str)):
                    if gv.strip().lower() in alias_lower:
                        matched_idx = pos
                        matched_name = f"{gv} (var[{col}])"
                        break
                if matched_idx is not None:
                    break

        if matched_idx is not None:
            vec = target[:, matched_idx].X
            arr = (vec.toarray().ravel() if hasattr(vec, "toarray") else np.asarray(vec).ravel()).astype(float)
            if require_raw_counts and not _is_integer_counts(arr):
                raise ValueError(
                    f"{gene_label} values in {src_name} are not non-negative integer counts; "
                    "pass raw counts in adata.raw or adata.X."
                )
            lib = np.asarray(target.X.sum(axis=1)).ravel().astype(float)
            return arr, matched_name, src_name, lib

    raise KeyError(f"Gene {gene_label} / aliases {list(aliases)} not found in adata or adata.raw.")


def fit_pseudobulk_nb_glm(
    pb_df: pd.DataFrame,
    cond_1: str,
    cond_2: str,
    design: str = "unpaired",
    min_donors: int = 3,
    alpha: float = 0.1,
) -> dict[str, Any]:
    """Fit a count-aware Negative Binomial GLM with log(library_size) offset on donor pseudobulk counts."""
    sub = pb_df[pb_df["condition"].isin([cond_1, cond_2])].copy()
    sub = sub[sub["library_size"] > 0].copy()

    n1 = int((sub["condition"] == cond_1).sum())
    n2 = int((sub["condition"] == cond_2).sum())
    base_res: dict[str, Any] = {
        "n_donors_1": n1,
        "n_donors_2": n2,
        "total_cells_1": int(sub.loc[sub["condition"] == cond_1, "n_cells"].sum()),
        "total_cells_2": int(sub.loc[sub["condition"] == cond_2, "n_cells"].sum()),
        "mean_cpm_1": np.nan,
        "mean_cpm_2": np.nan,
        "log2_fc": np.nan,
        "se_log2_fc": np.nan,
        "ci_low": np.nan,
        "ci_high": np.nan,
        "raw_p_value": np.nan,
        "model_formula": "",
        "design": design,
        "status": "INSUFFICIENT_DONORS",
    }
    if n1 < min_donors or n2 < min_donors:
        return base_res

    if design == "paired":
        if "pair_id" not in sub.columns:
            raise ValueError("Paired design requires 'pair_id' column in pseudobulk table.")
        pair_counts = sub.groupby("pair_id")["condition"].nunique()
        valid_pairs = pair_counts[pair_counts == 2].index
        sub = sub[sub["pair_id"].isin(valid_pairs)].copy()
        if sub["pair_id"].nunique() < min_donors:
            base_res["status"] = "INSUFFICIENT_COMPLETE_PAIRS"
            return base_res
        base_res["n_donors_1"] = int((sub["condition"] == cond_1).sum())
        base_res["n_donors_2"] = int((sub["condition"] == cond_2).sum())
        base_res["total_cells_1"] = int(sub.loc[sub["condition"] == cond_1, "n_cells"].sum())
        base_res["total_cells_2"] = int(sub.loc[sub["condition"] == cond_2, "n_cells"].sum())
        formula = "gene_counts ~ is_case + C(pair_id) + offset(log_lib)"
        pair_dummies = pd.get_dummies(sub["pair_id"].astype(str), drop_first=True, dtype=float)
    elif design == "unpaired":
        if sub["donor_id"].duplicated().any():
            raise ValueError(
                "Duplicate donor_id detected across conditions under 'unpaired' design; "
                "specify --design paired --pair-col <col>."
            )
        formula = "gene_counts ~ is_case + offset(log_lib)"
        pair_dummies = pd.DataFrame(index=sub.index)
    else:
        raise ValueError(f"Unsupported design '{design}'. Use 'unpaired' or 'paired'.")

    cpm = (sub["gene_counts"] / sub["library_size"]) * 1e4
    base_res["mean_cpm_1"] = float(cpm[sub["condition"] == cond_1].mean())
    base_res["mean_cpm_2"] = float(cpm[sub["condition"] == cond_2].mean())

    if np.all(sub["gene_counts"].to_numpy() == 0):
        base_res["status"] = "ALL_ZERO_COUNTS"
        return base_res

    base_res["model_formula"] = formula
    sub["is_case"] = (sub["condition"] == cond_1).astype(float)
    X = pd.concat([pd.Series(1.0, index=sub.index, name="intercept"), sub[["is_case"]], pair_dummies], axis=1)
    y = sub["gene_counts"].to_numpy(dtype=float)
    offset = np.log(np.maximum(sub["library_size"].to_numpy(dtype=float), 1.0))

    try:
        glm = sm.GLM(y, X, family=sm.families.NegativeBinomial(alpha=alpha), offset=offset)
        fit = glm.fit(maxiter=200)
        beta = float(fit.params["is_case"])
        se = float(fit.bse["is_case"])
        pval = float(fit.pvalues["is_case"])
        if not (np.isfinite(beta) and np.isfinite(se) and se > 0 and np.isfinite(pval)):
            base_res["status"] = "NON_FINITE_FIT"
            return base_res
        if se > 20.0:
            base_res["status"] = "COMPLETE_SEPARATION_WARNING"
        else:
            base_res["status"] = "OK" if getattr(fit, "converged", True) else "CONVERGENCE_WARNING"
        ln2 = float(np.log(2.0))
        lfc = beta / ln2
        se_lfc = se / ln2
        base_res.update({
            "log2_fc": lfc,
            "se_log2_fc": se_lfc,
            "ci_low": lfc - 1.96 * se_lfc,
            "ci_high": lfc + 1.96 * se_lfc,
            "raw_p_value": pval,
        })
        return base_res
    except Exception as exc:
        base_res["status"] = f"FIT_ERROR: {exc}"
        return base_res


def _reml_tau2(yi: np.ndarray, vi: np.ndarray) -> float:
    k = len(yi)
    if k < 2:
        return 0.0

    def neg_reml_ll(tau2: float) -> float:
        w = 1.0 / (vi + tau2)
        sw = float(np.sum(w))
        mu = float(np.sum(w * yi) / sw)
        resid = yi - mu
        return 0.5 * (float(np.sum(np.log(vi + tau2))) + float(np.log(sw)) + float(np.sum(w * resid ** 2)))

    res = optimize.minimize_scalar(neg_reml_ll, bounds=(0.0, max(100.0, float(np.var(yi) * 10.0))), method="bounded")
    return float(max(0.0, res.x)) if res.success else 0.0


def pool_meta_effects(
    yi: np.ndarray,
    sei: np.ndarray,
    estimator: str = "reml-hk",
) -> dict[str, Any]:
    """Pool study-level effect sizes using REML + modified Hartung-Knapp (default) or DerSimonian-Laird."""
    yi = np.asarray(yi, dtype=float)
    sei = np.asarray(sei, dtype=float)
    valid = np.isfinite(yi) & np.isfinite(sei) & (sei > 0)
    yi, sei = yi[valid], sei[valid]
    k = len(yi)

    if k == 0:
        return {
            "k_datasets": 0, "estimator": estimator, "pooled_log2_fc": np.nan, "se_pooled": np.nan,
            "ci_low": np.nan, "ci_high": np.nan, "p_value": np.nan, "tau2": np.nan, "i2_pct": np.nan,
            "small_k_warning": "NO_VALID_STUDIES",
        }
    if k == 1:
        y0, se0 = float(yi[0]), float(sei[0])
        return {
            "k_datasets": 1, "estimator": estimator, "pooled_log2_fc": y0, "se_pooled": se0,
            "ci_low": y0 - 1.96 * se0, "ci_high": y0 + 1.96 * se0,
            "p_value": float(2.0 * stats.norm.sf(abs(y0 / se0))),
            "tau2": np.nan, "i2_pct": np.nan,
            "small_k_warning": "SINGLE_STUDY_ONLY",
        }

    vi = np.maximum(sei ** 2, 1e-8)
    wi = 1.0 / vi
    sum_w = float(np.sum(wi))
    y_fe = float(np.sum(wi * yi) / sum_w)
    q_stat = float(np.sum(wi * (yi - y_fe) ** 2))
    df = k - 1
    i2 = max(0.0, ((q_stat - df) / q_stat) * 100.0) if q_stat > 0 else 0.0

    if estimator == "dl":
        c_denom = sum_w - (float(np.sum(wi ** 2)) / sum_w)
        tau2 = max(0.0, (q_stat - df) / c_denom) if c_denom > 0 else 0.0
        wi_re = 1.0 / (vi + tau2)
        sum_w_re = float(np.sum(wi_re))
        y_re = float(np.sum(wi_re * yi) / sum_w_re)
        se_re = float(np.sqrt(1.0 / sum_w_re))
        p_val = float(2.0 * stats.norm.sf(abs(y_re / se_re)))
        ci_lo, ci_hi = y_re - 1.96 * se_re, y_re + 1.96 * se_re
    elif estimator == "reml-hk":
        tau2 = _reml_tau2(yi, vi)
        wi_re = 1.0 / (vi + tau2)
        sum_w_re = float(np.sum(wi_re))
        y_re = float(np.sum(wi_re * yi) / sum_w_re)
        q_hk = float(np.sum(wi_re * (yi - y_re) ** 2) / df)
        # Modified/truncated Hartung-Knapp prevents paradoxical CI narrowing for small k
        se_re = float(np.sqrt(max(1.0, q_hk) / sum_w_re))
        t_crit = float(stats.t.ppf(0.975, df=df))
        p_val = float(2.0 * stats.t.sf(abs(y_re / se_re), df=df))
        ci_lo, ci_hi = y_re - t_crit * se_re, y_re + t_crit * se_re
    else:
        raise ValueError(f"Unsupported estimator '{estimator}'. Use 'reml-hk' or 'dl'.")

    warn = "LOW_K_UNRELIABLE_HETEROGENEITY" if k < 5 else ("SMALL_K_NO_PUB_BIAS_TEST" if k < 10 else "OK")
    return {
        "k_datasets": k,
        "estimator": estimator,
        "pooled_log2_fc": y_re,
        "se_pooled": se_re,
        "ci_low": ci_lo,
        "ci_high": ci_hi,
        "p_value": p_val,
        "tau2": tau2,
        "i2_pct": i2,
        "small_k_warning": warn,
    }


def _file_sha256(path: Path) -> str:
    h = hashlib.sha256()
    with open(path, "rb") as f:
        for chunk in iter(lambda: f.read(1024 * 1024), b""):
            h.update(chunk)
    return h.hexdigest()


def write_run_manifest(
    out_dir: Path,
    script_name: str,
    params: dict[str, Any],
    input_paths: Sequence[Path],
    seed: int | None = None,
) -> Path:
    """Emit a machine-readable run_manifest.json recording provenance and checksums."""
    try:
        git_sha = subprocess.check_output(["git", "rev-parse", "HEAD"], text=True, stderr=subprocess.DEVNULL).strip()
    except Exception:
        git_sha = "unknown"

    pkgs = {}
    for pkg in ("pandas", "numpy", "scipy", "statsmodels", "anndata", "scanpy", "matplotlib"):
        try:
            pkgs[pkg] = metadata.version(pkg)
        except metadata.PackageNotFoundError:
            pass

    inputs_info = []
    for p in input_paths:
        if p.exists() and p.is_file():
            inputs_info.append({"path": str(p), "size_bytes": p.stat().st_size, "sha256": _file_sha256(p)})

    manifest = {
        "script": script_name,
        "timestamp_utc": datetime.now(timezone.utc).isoformat(),
        "git_sha": git_sha,
        "python_version": sys.version.split()[0],
        "platform": platform.platform(),
        "package_versions": pkgs,
        "random_seed": seed,
        "parameters": {k: str(v) if isinstance(v, Path) else v for k, v in params.items()},
        "inputs": inputs_info,
    }
    out_dir.mkdir(parents=True, exist_ok=True)
    m_path = out_dir / "run_manifest.json"
    m_path.write_text(json.dumps(manifest, indent=2, default=str), encoding="utf-8")
    return m_path
