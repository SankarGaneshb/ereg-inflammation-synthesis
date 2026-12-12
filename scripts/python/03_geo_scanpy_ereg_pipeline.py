from __future__ import annotations

import argparse
from pathlib import Path
import re
from typing import Iterable
import GEOparse
import numpy as np
import pandas as pd
import requests
import scanpy as sc

DEFAULT_GENE_ALIASES = ["EREG", "Ereg", "ENSG00000124882", "ENSMUSG00000029377", "Epiregulin", "epiregulin", "EPR"]
DEFAULT_CELLTYPE_COLS = ["cell_type", "celltype", "cluster", "cell_cluster", "major_cell_type", "annot", "annotation", "leiden", "louvain"]
SC_KEYWORDS = ("single cell", "single-cell", "scrna", "snrna", "10x", "droplet", "smart-seq")
DISEASE_TISSUE_KEYWORDS = ("rheumatoid arthritis", "synovium", "synovial", "psoriasis", "psoriatic", "keratinocyte", "dermal fibroblast")

def search_geo_esearch(query: str, retmax: int = 50) -> list[str]:
    r = requests.get("https://eutils.ncbi.nlm.nih.gov/entrez/eutils/esearch.fcgi",
                     params={"db": "gds", "term": query, "retmax": retmax, "retmode": "json"}, timeout=30)
    r.raise_for_status()
    ids = r.json().get("esearchresult", {}).get("idlist", [])
    if not ids:
        return []
    sr = requests.get("https://eutils.ncbi.nlm.nih.gov/entrez/eutils/esummary.fcgi",
                      params={"db": "gds", "id": ",".join(ids), "retmode": "json"}, timeout=30)
    sr.raise_for_status()
    summaries = sr.json().get("result", {})
    out, seen = [], set()
    for uid in ids:
        acc = str(summaries.get(uid, {}).get("accession", "")).strip()
        if acc.startswith("GSE") and acc not in seen:
            seen.add(acc)
            out.append(acc)
    return out

def _fetch_esummary_gse(gse_id: str) -> dict:
    r = requests.get(
        "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/esearch.fcgi",
        params={"db": "gds", "term": f"{gse_id}[Accession]", "retmode": "json"},
        timeout=20,
    )
    r.raise_for_status()
    ids = r.json().get("esearchresult", {}).get("idlist", [])
    if not ids:
        return {}
    sr = requests.get(
        "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/esummary.fcgi",
        params={"db": "gds", "id": ids[0], "retmode": "json"},
        timeout=20,
    )
    sr.raise_for_status()
    return sr.json().get("result", {}).get(ids[0], {})


def fetch_geo_metadata_with_geoparse(accessions: Iterable[str], destdir: Path) -> pd.DataFrame:
    destdir.mkdir(parents=True, exist_ok=True)
    rows = []
    for gse_id in accessions:
        gse_id = gse_id.strip().upper()
        if not gse_id:
            continue
        try:
            gse = GEOparse.get_GEO(geo=gse_id, destdir=str(destdir), silent=True, how="brief")
            meta = gse.metadata
            title = " | ".join(meta.get("title", []))
            summary = " | ".join(meta.get("summary", []))
            design = " | ".join(meta.get("overall_design", []))
            supp = " | ".join(meta.get("supplementary_file", []))

            if not title:
                esum = _fetch_esummary_gse(gse_id)
                title = str(esum.get("title", "")).strip()
                summary = summary or str(esum.get("summary", "")).strip()
                supp = supp or str(esum.get("suppfile", "")).strip()

            gsm_texts = []
            gsm_supps = []
            for gsm in list(gse.gsms.values())[:5]:
                gm = gsm.metadata
                for key in ("title", "source_name_ch1", "characteristics_ch1", "extract_protocol_ch1", "data_processing"):
                    gsm_texts.extend(gm.get(key, []))
                gsm_supps.extend(gm.get("supplementary_file", []))
            if not supp and gsm_supps:
                supp = " | ".join(dict.fromkeys(gsm_supps))

            blob = f"{title} {summary} {design} {supp} {' '.join(gsm_texts)}".lower()
            rows.append({
                "gse_id": gse_id,
                "title": title,
                "n_samples": len(gse.gsms),
                "sc_keyword_hits": ", ".join([k for k in SC_KEYWORDS if k in blob]) or "None",
                "ra_pso_keyword_hits": ", ".join([k for k in DISEASE_TISSUE_KEYWORDS if k in blob]) or "None",
                "has_sc_or_matrix_hint": bool(any(k in blob for k in SC_KEYWORDS) or re.search(r"\.h5ad\b|\.mtx(?:\.gz)?\b|10x|mtx", f"{supp} {' '.join(gsm_texts)}", re.I)),
                "supplementary_files": supp,
                "status": "OK",
            })
        except Exception as exc:
            rows.append({"gse_id": gse_id, "title": "", "n_samples": np.nan, "sc_keyword_hits": "", "ra_pso_keyword_hits": "", "has_sc_or_matrix_hint": False, "supplementary_files": "", "status": f"ERROR: {exc}"})
    return pd.DataFrame(rows)

def resolve_gene_vector(adata: sc.AnnData, aliases: list[str], use_raw: bool = True) -> tuple[np.ndarray, str, str]:
    alias_lower = {a.lower() for a in aliases}
    candidates = [("adata.raw", adata.raw.to_adata())] if (use_raw and adata.raw is not None) else []
    candidates.append(("adata.X", adata))
    for src, target in candidates:
        for idx, vn in enumerate(target.var_names):
            if str(vn).lower() in alias_lower:
                vec = target[:, idx].X
                return (vec.toarray().ravel() if hasattr(vec, "toarray") else np.asarray(vec).ravel()).astype(float), str(vn), src
        for col in target.var.columns:
            for pos, gv in enumerate(target.var[col].astype(str)):
                if gv.strip().lower() in alias_lower:
                    vec = target[:, pos].X
                    return (vec.toarray().ravel() if hasattr(vec, "toarray") else np.asarray(vec).ravel()).astype(float), f"{gv} (var[{col}])", src
    raise KeyError(f"Could not find EREG or aliases {aliases}")

def summarize_h5ad_ereg(h5ad_path: Path, celltype_col: str | None = None, use_raw: bool = True) -> pd.DataFrame:
    adata = sc.read_h5ad(h5ad_path)
    col = celltype_col if celltype_col else next((c for c in DEFAULT_CELLTYPE_COLS if c in adata.obs.columns), None)
    if not col or col not in adata.obs.columns:
        raise KeyError(f"Cell-type column not found in {list(adata.obs.columns)}")
    expr, matched_gene, src = resolve_gene_vector(adata, DEFAULT_GENE_ALIASES, use_raw=use_raw)
    obs_df = pd.DataFrame({"cell_type": adata.obs[col].astype(str).fillna("Unknown").values, "ereg": expr})
    rows = []
    for ct, grp in obs_df.groupby("cell_type", sort=False):
        v = grp["ereg"].to_numpy(dtype=float)
        pos = v > 0
        rows.append({
            "h5ad_file": h5ad_path.name,
            "matched_gene": matched_gene,
            "expr_source": src,
            "cell_type": ct,
            "n_cells": len(v),
            "n_ereg_pos": int(np.sum(pos)),
            "pct_ereg_pos": round(float(np.mean(pos) * 100.0), 2),
            "mean_ereg": round(float(np.mean(v)), 4),
            "sd_ereg": round(float(np.std(v, ddof=1)) if len(v) > 1 else 0.0, 4),
            "median_ereg": round(float(np.median(v)), 4),
        })
    return pd.DataFrame(rows).sort_values(["mean_ereg", "pct_ereg_pos"], ascending=[False, False]).reset_index(drop=True)

def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--gse", nargs="*", default=[])
    parser.add_argument("--geo-query", type=str, default=None)
    parser.add_argument("--search-geo", action="store_true")
    parser.add_argument("--retmax", type=int, default=30)
    parser.add_argument("--geo-dir", type=Path, default=Path("data/geo_cache"))
    parser.add_argument("--h5ad", nargs="*", type=Path, default=[])
    parser.add_argument("--celltype-col", type=str, default=None)
    parser.add_argument("--no-raw", action="store_true")
    parser.add_argument("--out-dir", type=Path, default=Path("outputs/tables"))
    args = parser.parse_args()

    args.out_dir.mkdir(parents=True, exist_ok=True)
    accs = [g.strip().upper() for g in args.gse if g.strip()]
    if not accs and (args.search_geo or args.geo_query):
        q = args.geo_query or '("rheumatoid arthritis"[All Fields] OR "synovium"[All Fields] OR "psoriasis"[All Fields]) AND ("single cell"[All Fields] OR "scRNA-seq"[All Fields] OR "10x"[All Fields]) AND "gse"[Entry Type]'
        accs = search_geo_esearch(q, retmax=args.retmax)
    if accs:
        fetch_geo_metadata_with_geoparse(accs, args.geo_dir).to_csv(args.out_dir / "geo_sc_candidates.csv", index=False)
    summaries = [summarize_h5ad_ereg(p, args.celltype_col, not args.no_raw) for p in args.h5ad if p.exists()]
    if summaries:
        pd.concat(summaries, ignore_index=True).to_csv(args.out_dir / "ereg_celltype_summary.csv", index=False)

if __name__ == "__main__":
    main()
