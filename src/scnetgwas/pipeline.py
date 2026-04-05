"""Main pipeline orchestration — integrates all modules."""

import os
import json
import logging
import numpy as np
import pandas as pd
import networkx as nx
import scanpy as sc

from .validation import (validate_gwas, validate_ppi, generate_qc_report,
                         validate_pipeline_params, validate_config_keys)
from .coexpression import coexpression_weights, differential_coexpression
from .network import build_network, compute_centrality, random_walk_restart
from .community import detect_communities, community_robustness, cross_validate_communities
from .enrichment import run_enrichment
from .gene_mapping import harmonize_gene_ids, load_mapping_table, detect_id_type
from .export import (export_network, plot_network, compute_stats,
                     write_reproducibility_manifest, generate_html_report)

logger = logging.getLogger(__name__)

# Try to import tqdm for progress bars (#13)
try:
    from tqdm import tqdm
    HAS_TQDM = True
except ImportError:
    HAS_TQDM = False
    def tqdm(iterable, **kwargs):
        return iterable


# Keep backward-compatible aliases for existing tests
def _validate_gwas(df):
    return validate_gwas(df)

def _validate_ppi(df):
    return validate_ppi(df)

def _coexpression_weights(adata_subset, gene_list, method="spearman"):
    return coexpression_weights(adata_subset, gene_list)

def _build_network(gwas, ppi, adata, cell_type=None, pval_threshold=None,
                   min_edge_weight=0.0, coexpression=True):
    return build_network(gwas, ppi, adata, cell_type=cell_type,
                         pval_threshold=pval_threshold,
                         min_edge_weight=min_edge_weight,
                         coexpression=coexpression)

def _detect_communities(G, method="louvain", resolution=1.0):
    return detect_communities(G, method=method, resolution=resolution)

def _compute_stats(G, node_to_comm=None):
    return compute_stats(G, node_to_comm)

def _export_network(G, outdir, prefix="network"):
    return export_network(G, outdir, prefix=prefix)

def _plot_network(G, outdir, prefix="network"):
    return plot_network(G, outdir, prefix=prefix)


def dry_run(gwas_path, ppi_path, adata_path, outdir,
            pval_threshold=None, cell_types=None,
            community_resolution=1.0, rwr_restart_prob=0.15,
            min_edge_weight=0.0, n_permutations=100, n_jobs=1,
            config=None):
    """Validate inputs and generate QC report without running analysis.

    Loads all input files, validates formats and parameter bounds,
    checks cell type availability, and writes a QC report.
    """
    if config:
        config = validate_config_keys(config)
        pval_threshold = config.get("pval_threshold", pval_threshold)
        community_resolution = config.get("community_resolution", community_resolution)
        rwr_restart_prob = config.get("rwr_restart_prob", rwr_restart_prob)
        min_edge_weight = config.get("min_edge_weight", min_edge_weight)
        n_permutations = config.get("n_permutations", n_permutations)
        n_jobs = config.get("n_jobs", n_jobs)
        cell_types = config.get("cell_types", cell_types)

    os.makedirs(outdir, exist_ok=True)

    # Load and validate inputs
    logger.info("=== DRY RUN: Validating inputs ===")

    if not os.path.isfile(gwas_path):
        raise FileNotFoundError(f"GWAS file not found: {gwas_path}")
    gwas = pd.read_csv(gwas_path, sep=None, engine="python")
    gwas = validate_gwas(gwas)
    logger.info("GWAS: %d genes loaded", len(gwas))

    if not os.path.isfile(ppi_path):
        raise FileNotFoundError(f"PPI file not found: {ppi_path}")
    ppi = pd.read_csv(ppi_path, sep=None, engine="python")
    ppi = validate_ppi(ppi)
    logger.info("PPI: %d edges loaded", len(ppi))

    if not os.path.isfile(adata_path):
        raise FileNotFoundError(f"AnnData file not found: {adata_path}")
    adata = sc.read_h5ad(adata_path)
    logger.info("AnnData: %d cells x %d genes", adata.n_obs, adata.n_vars)

    # Validate parameters
    validate_pipeline_params(
        pval_threshold=pval_threshold,
        community_resolution=community_resolution,
        rwr_restart_prob=rwr_restart_prob,
        min_edge_weight=min_edge_weight,
        n_permutations=n_permutations,
        n_jobs=n_jobs,
        cell_types=cell_types,
        adata=adata,
    )
    logger.info("All parameter bounds validated")

    # Generate QC report
    qc_data = generate_qc_report(gwas, ppi, adata, outdir)

    logger.info("=== DRY RUN COMPLETE: All inputs valid ===")
    if qc_data.get("warnings"):
        logger.warning("QC warnings found — review %s/qc_report.json", outdir)
    else:
        logger.info("No QC warnings — inputs look good")

    return qc_data


def run_pipeline(gwas_path, ppi_path, adata_path, outdir,
                 pval_threshold=None, cell_types=None,
                 community_method="louvain", community_resolution=1.0,
                 min_edge_weight=0.0, coexpression=True,
                 plot=True, config=None,
                 # New parameters for enhancements
                 enrichment=False, gene_sets="GO_Biological_Process_2023",
                 rwr=False, rwr_restart_prob=0.15, rwr_seed_genes=None,
                 differential=False, condition_col="condition",
                 case_label="case", control_label="control",
                 use_string_scores=False,
                 multi_gwas_paths=None,
                 centrality=True,
                 n_jobs=1,
                 gene_mapping_path=None, target_id_type="symbol",
                 qc_report=True,
                 robustness=False, n_permutations=100,
                 cross_validation=False,
                 html_report=True):
    """Run the full scNetGWAS pipeline.

    Parameters
    ----------
    gwas_path : str
        Path to GWAS gene-level results.
    ppi_path : str
        Path to PPI network file.
    adata_path : str
        Path to AnnData h5ad file.
    outdir : str
        Output directory.
    pval_threshold : float, optional
        Keep only GWAS genes with p-value <= threshold.
    cell_types : list of str, optional
        Build separate networks per cell type.
    community_method : str
        Community detection method.
    community_resolution : float
        Resolution for Louvain.
    min_edge_weight : float
        Minimum edge weight to keep.
    coexpression : bool
        Compute co-expression edge weights.
    plot : bool
        Generate network plots.
    config : dict, optional
        Config overrides.
    enrichment : bool
        Run pathway enrichment on communities.
    gene_sets : str
        Gene set library for enrichment.
    rwr : bool
        Run random walk with restart.
    rwr_restart_prob : float
        RWR restart probability.
    rwr_seed_genes : list of str, optional
        Seed genes for RWR.
    differential : bool
        Compute differential co-expression.
    condition_col : str
        Column in adata.obs for case/control.
    case_label, control_label : str
        Labels for case/control in condition_col.
    use_string_scores : bool
        Use STRING confidence scores.
    multi_gwas_paths : list of str, optional
        Additional GWAS files for multi-trait integration.
    centrality : bool
        Compute centrality metrics.
    n_jobs : int
        Parallel workers for co-expression.
    gene_mapping_path : str, optional
        Path to gene ID mapping table.
    target_id_type : str
        Target gene ID type for harmonization.
    qc_report : bool
        Generate input QC report.
    robustness : bool
        Run community robustness testing.
    n_permutations : int
        Number of permutations for robustness.
    cross_validation : bool
        Run leave-one-cell-type-out cross-validation.
    html_report : bool
        Generate HTML report.
    """
    # Apply config overrides
    if config:
        config = validate_config_keys(config)
        pval_threshold = config.get("pval_threshold", pval_threshold)
        cell_types = config.get("cell_types", cell_types)
        community_method = config.get("community_method", community_method)
        community_resolution = config.get("community_resolution", community_resolution)
        min_edge_weight = config.get("min_edge_weight", min_edge_weight)
        coexpression = config.get("coexpression", coexpression)
        plot = config.get("plot", plot)
        enrichment = config.get("enrichment", enrichment)
        gene_sets = config.get("gene_sets", gene_sets)
        rwr = config.get("rwr", rwr)
        rwr_restart_prob = config.get("rwr_restart_prob", rwr_restart_prob)
        differential = config.get("differential", differential)
        condition_col = config.get("condition_col", condition_col)
        use_string_scores = config.get("use_string_scores", use_string_scores)
        centrality = config.get("centrality", centrality)
        n_jobs = config.get("n_jobs", n_jobs)
        qc_report = config.get("qc_report", qc_report)
        robustness = config.get("robustness", robustness)
        n_permutations = config.get("n_permutations", n_permutations)
        cross_validation = config.get("cross_validation", cross_validation)
        html_report = config.get("html_report", html_report)

    os.makedirs(outdir, exist_ok=True)
    logger.info("Output directory: %s", outdir)

    # ── Load data with validation ──────────────────────────────────────
    logger.info("Loading GWAS data from %s", gwas_path)
    if not os.path.isfile(gwas_path):
        raise FileNotFoundError(f"GWAS file not found: {gwas_path}")
    gwas = pd.read_csv(gwas_path, sep=None, engine="python")
    gwas = validate_gwas(gwas)

    logger.info("Loading PPI data from %s", ppi_path)
    if not os.path.isfile(ppi_path):
        raise FileNotFoundError(f"PPI file not found: {ppi_path}")
    ppi = pd.read_csv(ppi_path, sep=None, engine="python")
    ppi = validate_ppi(ppi)

    logger.info("Loading AnnData from %s", adata_path)
    if not os.path.isfile(adata_path):
        raise FileNotFoundError(f"AnnData file not found: {adata_path}")
    adata = sc.read_h5ad(adata_path)
    logger.info("AnnData: %d cells x %d genes", adata.n_obs, adata.n_vars)

    # ── Validate pipeline parameters ──────────────────────────────────
    validate_pipeline_params(
        pval_threshold=pval_threshold,
        community_resolution=community_resolution,
        rwr_restart_prob=rwr_restart_prob,
        min_edge_weight=min_edge_weight,
        n_permutations=n_permutations,
        n_jobs=n_jobs,
        cell_types=cell_types,
        adata=adata,
    )

    # ── Gene ID harmonization (#14) ───────────────────────────────────
    if gene_mapping_path:
        mapping_df = load_mapping_table(gene_mapping_path)
        gwas, ppi, adata = harmonize_gene_ids(gwas, ppi, adata, mapping_df,
                                              target_type=target_id_type)

    # ── Multiple GWAS integration (#5) ────────────────────────────────
    gwas_input = gwas
    if multi_gwas_paths:
        gwas_list = [gwas]
        for path in multi_gwas_paths:
            if not os.path.isfile(path):
                raise FileNotFoundError(f"Additional GWAS file not found: {path}")
            extra = pd.read_csv(path, sep=None, engine="python")
            extra = validate_gwas(extra)
            gwas_list.append(extra)
        gwas_input = gwas_list

    # ── Input QC report (#15) ─────────────────────────────────────────
    qc_data = None
    if qc_report:
        qc_gwas = gwas_input if not isinstance(gwas_input, list) else gwas_input[0]
        qc_data = generate_qc_report(qc_gwas, ppi, adata, outdir)

    # ── Determine cell types ──────────────────────────────────────────
    if cell_types is None:
        if "cell_type" in adata.obs.columns:
            available = sorted(adata.obs["cell_type"].unique())
            logger.info("Available cell types: %s", available)
        targets = [None]
    else:
        targets = cell_types

    all_stats = {}
    all_centrality = {}
    all_enrichment = {}
    all_robustness = {}
    all_rwr_scores = {}

    # ── Process each cell type / global ───────────────────────────────
    for ct in tqdm(targets, desc="Cell types", disable=not HAS_TQDM):
        label = ct if ct else "all_cells"
        logger.info("=" * 60)
        logger.info("Building network for: %s", label)

        # Build network
        G = build_network(gwas_input, ppi, adata, cell_type=ct,
                          pval_threshold=pval_threshold,
                          min_edge_weight=min_edge_weight,
                          coexpression=coexpression,
                          use_string_scores=use_string_scores)

        # Community detection
        node_to_comm = {}
        if G.number_of_nodes() > 0:
            node_to_comm = detect_communities(G, method=community_method,
                                              resolution=community_resolution)

        # Centrality metrics (#6)
        cent_df = None
        if centrality and G.number_of_nodes() > 0:
            cent_df = compute_centrality(G)
            cent_df.to_csv(os.path.join(outdir, f"centrality_{label}.csv"), index=False)
            all_centrality[label] = cent_df

        # Random walk with restart (#2)
        if rwr and G.number_of_nodes() > 0:
            rwr_result = random_walk_restart(G, seed_genes=rwr_seed_genes,
                                            restart_prob=rwr_restart_prob)
            all_rwr_scores[label] = rwr_result
            # Save RWR scores
            rwr_df = pd.DataFrame([
                {"gene": g, "rwr_score": s}
                for g, s in sorted(rwr_result.items(), key=lambda x: x[1], reverse=True)
            ])
            rwr_df.to_csv(os.path.join(outdir, f"rwr_scores_{label}.csv"), index=False)

        # Differential co-expression (#3)
        if differential and G.number_of_nodes() > 0:
            try:
                diff_results = differential_coexpression(
                    adata, list(G.nodes()), condition_col=condition_col,
                    case_label=case_label, control_label=control_label)
                diff_df = pd.DataFrame([
                    {"geneA": k[0], "geneB": k[1], **v}
                    for k, v in diff_results.items()
                ]).sort_values("abs_diff", ascending=False)
                diff_df.to_csv(os.path.join(outdir, f"diff_coexpr_{label}.csv"), index=False)
            except ValueError as e:
                logger.warning("Differential co-expression skipped for %s: %s", label, e)

        # Pathway enrichment (#1)
        if enrichment and G.number_of_nodes() > 0:
            enr = run_enrichment(G, node_to_comm, gene_sets=gene_sets,
                                outdir=outdir, prefix=f"network_{label}")
            all_enrichment[label] = enr

        # Community robustness (#16)
        if robustness and G.number_of_nodes() > 2 and G.number_of_edges() > 1:
            rob = community_robustness(G, method=community_method,
                                       resolution=community_resolution,
                                       n_permutations=n_permutations)
            all_robustness[label] = rob

        # Summary statistics
        stats = compute_stats(G, node_to_comm, centrality_df=cent_df)
        all_stats[label] = stats
        logger.info("Stats for %s: %s", label, json.dumps(stats, indent=2, default=str))

        # Export in multiple formats
        prefix = f"network_{label}"
        export_network(G, outdir, prefix=prefix)

        # Visualization
        if plot:
            plot_network(G, outdir, prefix=prefix)

    # ── Cross-validation (#17) ────────────────────────────────────────
    crossval_results = None
    if cross_validation and cell_types and len(cell_types) > 1:
        logger.info("Running leave-one-cell-type-out cross-validation")
        # Build reference network with all cells
        G_ref = build_network(gwas_input, ppi, adata, coexpression=False)
        if G_ref.number_of_nodes() > 0:
            detect_communities(G_ref, method=community_method,
                               resolution=community_resolution)
            crossval_results = cross_validate_communities(
                G_ref, adata, gwas if not isinstance(gwas_input, list) else gwas_input[0],
                ppi, cell_types, method=community_method,
                resolution=community_resolution)
            crossval_path = os.path.join(outdir, "cross_validation.json")
            with open(crossval_path, "w") as f:
                json.dump(crossval_results, f, indent=2, default=str)

    # ── Write combined summary ────────────────────────────────────────
    summary_path = os.path.join(outdir, "summary_stats.json")
    with open(summary_path, "w") as f:
        json.dump(all_stats, f, indent=2, default=str)
    logger.info("Summary statistics written to %s", summary_path)

    # ── Reproducibility manifest (#11) ────────────────────────────────
    input_files = {"gwas": gwas_path, "ppi": ppi_path, "adata": adata_path}
    if multi_gwas_paths:
        for i, p in enumerate(multi_gwas_paths):
            input_files[f"gwas_extra_{i}"] = p
    if gene_mapping_path:
        input_files["gene_mapping"] = gene_mapping_path

    params = {
        "pval_threshold": pval_threshold,
        "cell_types": cell_types,
        "community_method": community_method,
        "community_resolution": community_resolution,
        "min_edge_weight": min_edge_weight,
        "coexpression": coexpression,
        "enrichment": enrichment,
        "rwr": rwr,
        "differential": differential,
        "use_string_scores": use_string_scores,
        "centrality": centrality,
        "robustness": robustness,
        "n_permutations": n_permutations,
        "cross_validation": cross_validation,
    }
    write_reproducibility_manifest(outdir, input_files, params)

    # ── HTML report (#10) ─────────────────────────────────────────────
    if html_report:
        generate_html_report(
            outdir, all_stats,
            qc_report=qc_data,
            enrichment_results=all_enrichment if enrichment else None,
            centrality_data=all_centrality if centrality else None,
            robustness_results=all_robustness if robustness else None,
            crossval_results={" ": crossval_results} if crossval_results else None,
            rwr_scores=all_rwr_scores if rwr else None,
        )

    return all_stats
