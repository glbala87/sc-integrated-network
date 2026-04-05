"""Input validation and QC reporting (#5, #15)."""

import os
import json
import logging
import numpy as np
import pandas as pd

logger = logging.getLogger(__name__)

# Valid keys accepted in config files
VALID_CONFIG_KEYS = {
    "pval_threshold", "cell_types", "community_method", "community_resolution",
    "min_edge_weight", "coexpression", "plot", "enrichment", "gene_sets",
    "rwr", "rwr_restart_prob", "differential", "condition_col", "case_label",
    "control_label", "use_string_scores", "centrality", "n_jobs", "qc_report",
    "robustness", "n_permutations", "cross_validation", "html_report",
}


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
    df = df[~bad]

    # Validate p-value range
    out_of_range = (df["pval"] < 0) | (df["pval"] > 1)
    if out_of_range.any():
        raise ValueError(
            f"GWAS p-values must be between 0 and 1. "
            f"Found {out_of_range.sum()} values outside range "
            f"(min={df['pval'].min()}, max={df['pval'].max()})")

    if (df["pval"] >= 0.05).all():
        logger.warning("No GWAS genes with p < 0.05 — results may be uninformative")

    # Check for duplicate genes
    dupes = df["gene"].duplicated()
    if dupes.any():
        logger.warning("GWAS contains %d duplicate gene entries — keeping first occurrence",
                        dupes.sum())
        df = df.drop_duplicates(subset="gene", keep="first")

    return df


def validate_ppi(df):
    """Validate PPI dataframe has required columns."""
    required = {"protein1", "protein2"}
    missing = required - set(df.columns)
    if missing:
        raise ValueError(f"PPI file missing required columns: {missing}. "
                         f"Found columns: {list(df.columns)}")

    # Validate STRING score range if present
    score_col = None
    if "combined_score" in df.columns:
        score_col = "combined_score"
    elif "score" in df.columns:
        score_col = "score"

    if score_col:
        if not pd.api.types.is_numeric_dtype(df[score_col]):
            raise ValueError(f"PPI '{score_col}' column must be numeric")
        smin, smax = df[score_col].min(), df[score_col].max()
        if smin < 0:
            raise ValueError(f"PPI scores must be non-negative (found min={smin})")
        if smax > 1000:
            logger.warning("PPI scores exceed 1000 (max=%s) — expected STRING format (0-1000)", smax)

    # Warn on duplicate edges
    edge_pairs = df.apply(lambda r: tuple(sorted([r["protein1"], r["protein2"]])), axis=1)
    n_dupes = edge_pairs.duplicated().sum()
    if n_dupes > 0:
        logger.warning("PPI contains %d duplicate edges — may cause ambiguous weights", n_dupes)

    return df


def validate_pipeline_params(pval_threshold=None, community_resolution=1.0,
                             rwr_restart_prob=0.15, min_edge_weight=0.0,
                             n_permutations=100, n_jobs=1,
                             cell_types=None, adata=None):
    """Validate pipeline parameter bounds before analysis starts."""
    if pval_threshold is not None:
        if not 0 < pval_threshold <= 1:
            raise ValueError(f"pval_threshold must be in (0, 1], got {pval_threshold}")

    if community_resolution <= 0:
        raise ValueError(f"community_resolution must be > 0, got {community_resolution}")

    if not 0 < rwr_restart_prob < 1:
        raise ValueError(f"rwr_restart_prob must be in (0, 1), got {rwr_restart_prob}")

    if min_edge_weight < 0:
        raise ValueError(f"min_edge_weight must be >= 0, got {min_edge_weight}")

    if n_permutations < 1:
        raise ValueError(f"n_permutations must be >= 1, got {n_permutations}")

    if n_jobs < 1:
        raise ValueError(f"n_jobs must be >= 1, got {n_jobs}")

    # Validate that requested cell types exist in AnnData
    if cell_types and adata is not None:
        if "cell_type" not in adata.obs.columns:
            raise ValueError("--cell-types specified but AnnData has no 'cell_type' column in obs")
        available = set(adata.obs["cell_type"].unique())
        unknown = set(cell_types) - available
        if unknown:
            raise ValueError(
                f"Cell types not found in AnnData: {sorted(unknown)}. "
                f"Available: {sorted(available)}")


def validate_config_keys(config):
    """Validate that config file keys are recognized parameters."""
    unknown = set(config.keys()) - VALID_CONFIG_KEYS
    if unknown:
        logger.warning("Unknown config keys (will be ignored): %s", sorted(unknown))
    return {k: v for k, v in config.items() if k in VALID_CONFIG_KEYS}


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
