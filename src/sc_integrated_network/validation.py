"""Input validation and QC reporting (#5, #15)."""

import os
import json
import logging
import numpy as np
import pandas as pd

logger = logging.getLogger(__name__)


def validate_gwas(df):
    """Validate GWAS dataframe has required columns."""
    required = {"gene", "pval"}
    missing = required - set(df.columns)
    if missing:
        raise ValueError(f"GWAS file missing required columns: {missing}. "
                         f"Found columns: {list(df.columns)}")
    if not pd.api.types.is_numeric_dtype(df["pval"]):
        raise ValueError("GWAS 'pval' column must be numeric")
    bad = df["pval"].isna()
    if bad.any():
        logger.warning("Dropping %d GWAS rows with missing p-values", bad.sum())
    return df[~bad]


def validate_ppi(df):
    """Validate PPI dataframe has required columns."""
    required = {"protein1", "protein2"}
    missing = required - set(df.columns)
    if missing:
        raise ValueError(f"PPI file missing required columns: {missing}. "
                         f"Found columns: {list(df.columns)}")
    return df


def generate_qc_report(gwas, ppi, adata, outdir):
    """Generate an input QC report before building networks (#15).

    Reports gene overlap stats, p-value distribution, cell counts per type,
    and flags potential issues.
    """
    report = {"warnings": []}

    # GWAS stats
    gwas_genes = set(gwas["gene"])
    report["gwas"] = {
        "total_genes": len(gwas_genes),
        "pval_min": float(gwas["pval"].min()),
        "pval_max": float(gwas["pval"].max()),
        "pval_median": float(gwas["pval"].median()),
        "significant_005": int((gwas["pval"] <= 0.05).sum()),
        "significant_5e8": int((gwas["pval"] <= 5e-8).sum()),
    }

    # PPI stats
    ppi_genes = set(ppi["protein1"]) | set(ppi["protein2"])
    report["ppi"] = {
        "total_edges": len(ppi),
        "total_genes": len(ppi_genes),
        "self_loops": int((ppi["protein1"] == ppi["protein2"]).sum()),
    }
    if "score" in ppi.columns or "combined_score" in ppi.columns:
        score_col = "combined_score" if "combined_score" in ppi.columns else "score"
        report["ppi"]["score_min"] = float(ppi[score_col].min())
        report["ppi"]["score_max"] = float(ppi[score_col].max())
        report["ppi"]["score_median"] = float(ppi[score_col].median())

    # AnnData stats
    sc_genes = set(adata.var_names)
    report["scrna"] = {
        "total_cells": adata.n_obs,
        "total_genes": adata.n_vars,
    }
    if "cell_type" in adata.obs.columns:
        ct_counts = adata.obs["cell_type"].value_counts().to_dict()
        report["scrna"]["cell_type_counts"] = {str(k): int(v) for k, v in ct_counts.items()}
    else:
        report["warnings"].append("No 'cell_type' column in AnnData obs — "
                                  "cell-type-specific analysis not possible")

    # Overlap stats
    gwas_ppi = gwas_genes & ppi_genes
    gwas_sc = gwas_genes & sc_genes
    ppi_sc = ppi_genes & sc_genes
    triple = gwas_genes & ppi_genes & sc_genes

    report["overlap"] = {
        "gwas_ppi": len(gwas_ppi),
        "gwas_scrna": len(gwas_sc),
        "ppi_scrna": len(ppi_sc),
        "all_three": len(triple),
        "gwas_ppi_pct": round(len(gwas_ppi) / max(len(gwas_genes), 1) * 100, 1),
        "gwas_scrna_pct": round(len(gwas_sc) / max(len(gwas_genes), 1) * 100, 1),
    }

    # Warnings
    if len(triple) == 0:
        report["warnings"].append("CRITICAL: No genes overlap across all three datasets")
    elif len(triple) < 10:
        report["warnings"].append(f"Low overlap: only {len(triple)} genes in all three datasets")

    if len(gwas_sc) < len(gwas_genes) * 0.1:
        report["warnings"].append(
            f"Only {report['overlap']['gwas_scrna_pct']}% of GWAS genes found in scRNA data")

    if report["gwas"]["significant_005"] == 0:
        report["warnings"].append("No GWAS genes with p < 0.05")

    if report["ppi"]["self_loops"] > 0:
        report["warnings"].append(
            f"PPI contains {report['ppi']['self_loops']} self-loops")

    # Log warnings
    for w in report["warnings"]:
        logger.warning("QC: %s", w)

    # Save report
    if outdir:
        os.makedirs(outdir, exist_ok=True)
        path = os.path.join(outdir, "qc_report.json")
        with open(path, "w") as f:
            json.dump(report, f, indent=2, default=str)
        logger.info("QC report written to %s", path)

    return report
